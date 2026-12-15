"""Tests for shared GUI/CLI run orchestration and direct outputs."""

from __future__ import annotations

from app_settings import UserSettings

import json
import sys
import tempfile
import unittest
import zipfile
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from queue import Queue
from types import SimpleNamespace
from unittest.mock import Mock, patch

import h5py
import numpy as np
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from app_settings import (  # noqa: E402
    UserSettings,
    normalize_pipeline_options,
)
from input_output.archives import extracted_zip_tree  # noqa: E402
from input_output.output_manager import OutputType  # noqa: E402
from input_output.writers.h5 import open_h5 as real_open_h5  # noqa: E402
from pipeline_engine import (
    ExecutionVariant, PipelineDescriptor, PipelineOption, ProcessPipeline, ProcessResult,
)
from pipeline_engine.execution.run_service import (  # noqa: E402
    RunResult,
    execute_run,
    expand_run_inputs,
    resolve_run_spec,
)
from utils.logger import Logger  # noqa: E402
from ui.controllers.progress import ProgressController  # noqa: E402
from ui.controllers.run import RunController  # noqa: E402


pytestmark = pytest.mark.usefixtures("inline_output_service")


def _write_input(root: Path, stem: str = "scan") -> Path:
    root.mkdir(parents=True, exist_ok=True)
    holo = root / f"{stem}.holo"
    holo.write_text("holo", encoding="utf-8")
    hd = root / stem / f"{stem}_HD" / "h5" / f"{stem}_HD_output.h5"
    dv = root / stem / f"{stem}_DV" / "h5" / f"{stem}_DV.h5"
    hd.parent.mkdir(parents=True)
    dv.parent.mkdir(parents=True)
    with h5py.File(hd, "w"):
        pass
    with h5py.File(dv, "w"):
        pass
    return holo


class _NoopPipeline(ProcessPipeline):
    name = "sample"
    description = "sample"
    available = True
    requires = []
    missing_deps = []

    def run(self, ctx):
        del ctx
        return None


class _VariantProducer(ProcessPipeline):
    name = "variant_source"
    description = "variant source"
    available = True
    requires = []
    missing_deps = []

    def run(self, ctx):
        ctx.publish_execution_variants(
            [
                ExecutionVariant(
                    name="primary",
                    state={"variant_value": 1},
                    output_namespace="ProcessingMoments",
                    artifact_namespace="primary",
                    provenance={"method": "primary", "velocity_estimation_method": "doppler_moments"},
                ),
                ExecutionVariant(
                    name="alternate",
                    state={"variant_value": 2},
                    output_namespace="ProcessingBandRatio",
                    artifact_namespace="alternate",
                    provenance={"method": "alternate", "velocity_estimation_method": "frequency_bands"},
                ),
            ]
        )


class _VariantConsumer(ProcessPipeline):
    name = "variant_consumer"
    description = "variant consumer"
    available = True
    requires = []
    missing_deps = []

    def run(self, ctx):
        ctx.output.h5.write("ProcessingMoments/VariantValue/value", ctx.state["variant_value"])
        ctx.output.h5.write(
            "ProcessingMoments/ArtifactNamespace/value",
            ctx.output.manager.artifact_folder,
        )


def test_run_controls_enable_run_buttons() -> None:
    minimal_run = Mock()
    advanced_run = Mock()
    controller = RunController.__new__(RunController)
    controller.app = SimpleNamespace(
        minimal_run_button=minimal_run,
        advanced_run_button=advanced_run,
    )

    controller._set_run_controls_enabled(False)

    minimal_run.configure.assert_called_once_with(state="disabled")
    advanced_run.configure.assert_called_once_with(state="disabled")


def test_gui_yields_during_a_log_backlog_and_saves_every_message(tmp_path, monkeypatch):
    logger = Logger(settings_path=tmp_path / "settings.json")
    monkeypatch.setattr(Logger, "_current", logger)
    callbacks = Queue()
    displayed = StringIO()
    widget = Mock()
    widget.insert.side_effect = lambda _index, text: displayed.write(text)
    widget.get.side_effect = lambda *_indices: displayed.getvalue()
    app = SimpleNamespace(
        after=lambda _delay, callback: callbacks.put(callback),
        run_log=widget,
        run_progress_var=Mock(),
        minimal_status_var=Mock(),
        _progress_total_units=1.0,
        _progress_completed_units=0.0,
        _pipeline_run_active=True,
        _pipeline_ui_events=Queue(),
    )
    app.progress_controller = ProgressController(app)
    app.progress_controller.reset_run_log("Starting run\n")
    widget.get.reset_mock()
    controller = RunController.__new__(RunController)
    controller.app = app

    messages = [f"[PERF] input région {index}" for index in range(500)]
    for message in messages[:200]:
        controller._queue_log(message)
    controller._queue_pipeline_ui_event("progress", None)
    for message in messages[200:]:
        controller._queue_log(message)
    output = tmp_path / "output.h5"
    controller._queue_pipeline_ui_event("success", RunResult((output,), ()))

    controller.drain_pipeline_ui_events()

    assert app._pipeline_run_active
    assert not callbacks.empty()
    assert messages[0] in logger.path.read_text(encoding="utf-8")
    assert messages[-1] not in displayed.getvalue()

    for _ in range(10):
        if callbacks.empty():
            break
        callbacks.get_nowait()()

    expected = "\n".join(("Starting run", *messages, f"Completed. Output file: {output}", ""))
    assert logger.path.read_text(encoding="utf-8") == displayed.getvalue() == expected
    assert widget.insert.call_count < len(messages)
    widget.get.assert_not_called()
    app.run_progress_var.set.assert_called_once_with(100.0)
    app.minimal_status_var.set.assert_called_once_with("Process ended.")
    assert not app._pipeline_run_active
    assert app._pipeline_ui_events is None


def _descriptor(*, visibility: str = "visible") -> PipelineDescriptor:
    return PipelineDescriptor(
        name="sample",
        description="sample",
        available=True,
        visibility=visibility,
        pipeline_factory=_NoopPipeline,
    )


def test_previous_publication_overlaps_the_next_acquisitions_scientific_work(tmp_path, monkeypatch):
    import shutil
    from threading import Event

    inputs = [_write_input(tmp_path / stem, stem) for stem in ('first', 'second')]
    copying, next_science = Event(), Event()
    copyfile = shutil.copyfile

    def run(ctx):
        stem = ctx.output.manager.layout.stem
        if stem == 'second':
            assert copying.wait(15), 'Previous output never reached publication'
            assert not first_output.exists()
        ctx.output.h5.write('Results/value', 1 if stem == 'first' else 2)
        if stem == 'second':
            next_science.set()

    descriptor = PipelineDescriptor(
        name='overlap', description='overlap', available=True,
        pipeline_factory=lambda: SimpleNamespace(name='overlap', run=run),
    )
    spec = resolve_run_spec(input_paths=inputs, target_names=['overlap'], pipelines=[descriptor], settings=UserSettings(values={}))
    first_output = spec.requests[0].output_manager.path_for(OutputType.H5)

    def copy(local, staging):
        if staging.parent == first_output.parent:
            copying.set()
            assert next_science.wait(15), 'Next scientific execution waited for publication'
        return copyfile(local, staging)

    monkeypatch.setattr('input_output.writers.h5_publication.shutil.copyfile', copy)
    result = execute_run(spec)
    assert result.succeeded, result.failures
    assert copying.is_set() and next_science.is_set() and len(result.outputs) == 2
    for expected, path in enumerate(result.outputs, start=1):
        with h5py.File(path) as output:
            assert output['Results/value'][()] == expected


class RunServiceTests(unittest.TestCase):
    @pytest.mark.usefixtures("real_output_service")
    def test_performance_summary_includes_pipeline_stage_and_publication(self) -> None:
        from pipeline_engine import StageGraph, StageSpec

        with tempfile.TemporaryDirectory() as temp_dir:
            holo = _write_input(Path(temp_dir))

            def run(ctx):
                del ctx
                return StageGraph((StageSpec("calculate", lambda stage_ctx: None),))

            descriptor = PipelineDescriptor(
                name="timed", description="timed pipeline", available=True,
                pipeline_factory=lambda: SimpleNamespace(
                    name="timed", run=run, source_path=__file__,
                ),
            )
            spec = resolve_run_spec(
                input_paths=[holo], target_names=["timed"], pipelines=[descriptor],
             settings=UserSettings(values={}))
            messages = []
            with patch.object(Logger, "_current", Logger(on_log=messages.append)):
                result = execute_run(spec)

            self.assertTrue(result.succeeded, result.failures)
            self.assertTrue(any("[PERF] START pipeline=timed variant=shared stage=calculate" in msg
                                for msg in messages))
            self.assertTrue(any("[PERF] SUMMARY pipeline=timed stage=calculate" in msg
                                for msg in messages))
            self.assertTrue(any("stage=hdf5_serialization" in msg for msg in messages))
            self.assertTrue(any("[PERF] SUMMARY accounted_wall=" in msg for msg in messages))

    def test_runtime_opens_each_input_once_during_initialization(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            holo = _write_input(root)
            hd_path = root / "scan" / "scan_HD" / "h5" / "scan_HD_output.h5"
            dv_path = root / "scan" / "scan_DV" / "h5" / "scan_DV.h5"
            with h5py.File(hd_path, "a") as hd:
                hd.create_dataset("registration", data=[1, 2, 3])
            with h5py.File(dv_path, "a") as dv:
                dv.create_dataset("app_versions", data=json.dumps({"DV_version": "test"}))
            spec = resolve_run_spec(
                input_paths=[holo], target_names=["sample"], pipelines=[_descriptor()],
             settings=UserSettings(values={}))
            with (
                patch("pipeline_engine.io.manager.open_h5", wraps=real_open_h5) as open_input,
                patch(
                    "input_output.writers.h5_initialization.open_h5",
                    side_effect=AssertionError("Initialization reopened an input"),
                ),
            ):
                result = execute_run(spec)
            self.assertTrue(result.succeeded, result.failures)
            self.assertEqual(2, open_input.call_count)
            with h5py.File(result.outputs[0], "r") as output:
                self.assertFalse(output.attrs["copy_hd_passthrough"])
                self.assertNotIn("Meta/registration", output)

    def test_hd_passthrough_can_be_enabled_for_a_run(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            holo = _write_input(root)
            hd_path = root / "scan" / "scan_HD" / "h5" / "scan_HD_output.h5"
            with h5py.File(hd_path, "a") as hd:
                hd.create_dataset("registration", data=[1, 2, 3])
            spec = resolve_run_spec(
                input_paths=[holo], target_names=["sample"], pipelines=[_descriptor()],
                settings=UserSettings(values={'copy_hd_passthrough': True}),
            )
            result = execute_run(spec)
            self.assertTrue(result.succeeded, result.failures)
            with h5py.File(result.outputs[0], "r") as output:
                self.assertTrue(output.attrs["copy_hd_passthrough"])
                np.testing.assert_array_equal(output["Meta/registration"][()], [1, 2, 3])

    def test_declared_variant_producer_fans_out_its_dag_dependents(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            holo = _write_input(root)
            producer = PipelineDescriptor(
                name="variant_source",
                description="variant source",
                available=True,
                visibility="hidden",
                dag_produces=("variant_data",),
                produces_execution_variants=True,
                pipeline_factory=_VariantProducer,
                execution_mode="process",
            )
            consumer = PipelineDescriptor(
                name="variant_consumer",
                description="variant consumer",
                available=True,
                dag_requires=("variant_data",),
                pipeline_factory=_VariantConsumer,
                execution_mode="process",
            )

            def report(ctx):
                self.assertEqual(1, ctx.output.h5.read("ProcessingMoments/VariantValue/value"))
                self.assertEqual(2, ctx.output.h5.read("ProcessingBandRatio/VariantValue/value"))
                return {"Report/complete": 1}

            report_pipeline = PipelineDescriptor(
                name="variant_report", description="variant report", available=True,
                dag_requires=("variant_data",), run_once=True,
                wait_for_artifacts=True, execution_mode="process",
                pipeline_factory=lambda: SimpleNamespace(
                    name="variant_report", run=report, source_path=__file__,
                ),
            )
            legacy_result = ProcessResult({"Report/preferred_variant/value": 1})

            def read_preferred_variant(ctx):
                self.assertEqual("primary", ctx.execution_variant.name)
                self.assertEqual("doppler_moments", ctx.velocity_estimation_method)
                self.assertEqual(1, ctx.state["variant_value"])
                self.assertIsNone(ctx.output.h5.processing_root)
                self.assertIsNone(ctx.output.manager.artifact_folder)
                return legacy_result

            # This independent consumer runs after the numerical pipelines.
            shared_pipeline = PipelineDescriptor(
                name="shared_consumer", description="shared consumer", available=True,
                wait_for_artifacts=True,
                pipeline_factory=lambda: SimpleNamespace(
                    name="shared_consumer", run=read_preferred_variant, source_path=__file__,
                ),
            )
            spec = resolve_run_spec(
                input_paths=[holo],
                target_names=["variant_consumer", "variant_report", "shared_consumer"],
                pipelines=[producer, consumer, report_pipeline, shared_pipeline],
                settings=UserSettings(values={}),
            )
            messages = []
            with patch.object(Logger, "_current", Logger(on_log=messages.append)):
                result = execute_run(spec)

            self.assertTrue(result.succeeded, result.failures)
            self.assertEqual(str(result.outputs[0]), legacy_result.output_h5_path)
            for stage in ("invocation", "output_serialization"):
                for event in ("START", "END"):
                    prefix = f"[PERF] {event} pipeline=shared_consumer variant=primary stage={stage} "
                    self.assertTrue(any(message.startswith(prefix) for message in messages))
            with h5py.File(result.outputs[0], "r") as output:
                self.assertEqual(1, output["Report/complete"][()])
                self.assertEqual(1, output["Report/preferred_variant/value"][()])
                self.assertEqual(1, output["ProcessingMoments/VariantValue/value"][()])
                self.assertEqual(2, output["ProcessingBandRatio/VariantValue/value"][()])
                self.assertEqual(
                    "primary",
                    output["ProcessingMoments/ArtifactNamespace/value"][()].decode(),
                )
                self.assertEqual(
                    "alternate",
                    output["ProcessingBandRatio/ArtifactNamespace/value"][()].decode(),
                )
                self.assertEqual(
                    ["primary", "alternate"],
                    list(output.attrs["execution_variants_completed"]),
                )

    def test_success_replaces_existing_output_with_direct_run(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            holo = _write_input(root)
            spec = resolve_run_spec(
                input_paths=[holo],
                target_names=["sample"],
                pipelines=[_descriptor()],
             settings=UserSettings(values={}))
            final_dir = spec.requests[0].output_manager.layout.ef_dir
            final_dir.mkdir(parents=True)
            (final_dir / "old.txt").write_text("old", encoding="utf-8")

            def fake_run(*, output_manager, **_kwargs):
                output_manager.prepare()
                (output_manager.layout.ef_dir / "new.txt").write_text(
                    "new", encoding="utf-8"
                )
                return output_manager.path_for(OutputType.H5)

            with patch(
                "pipeline_engine.execution.run_service.run_pipelines_to_output",
                side_effect=fake_run,
            ):
                result = execute_run(spec)

            self.assertTrue(result.succeeded)
            self.assertFalse((final_dir / "old.txt").exists())
            self.assertEqual("new", (final_dir / "new.txt").read_text(encoding="utf-8"))
            self.assertFalse(list(final_dir.parent.glob(".*eyeflow-staging-*")))

    def test_failed_direct_run_leaves_partial_output(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            holo = _write_input(root)
            spec = resolve_run_spec(
                input_paths=[holo],
                target_names=["sample"],
                pipelines=[_descriptor()],
             settings=UserSettings(values={}))
            final_dir = spec.requests[0].output_manager.layout.ef_dir
            final_dir.mkdir(parents=True)
            marker = final_dir / "old.txt"
            marker.write_text("old", encoding="utf-8")

            def fake_failure(*, output_manager, **_kwargs):
                output_manager.prepare()
                (output_manager.layout.ef_dir / "partial.txt").write_text(
                    "partial", encoding="utf-8"
                )
                raise RuntimeError("analysis failed")

            with patch(
                "pipeline_engine.execution.run_service.run_pipelines_to_output",
                side_effect=fake_failure,
            ):
                result = execute_run(spec)

            self.assertEqual(1, len(result.failures))
            self.assertFalse(marker.exists())
            self.assertEqual(
                "partial", (final_dir / "partial.txt").read_text(encoding="utf-8")
            )
            self.assertFalse(list(final_dir.parent.glob(".*eyeflow-staging-*")))

    def test_direct_run_refuses_to_replace_non_directory_output(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            holo = _write_input(root)
            spec = resolve_run_spec(
                input_paths=[holo],
                target_names=["sample"],
                pipelines=[_descriptor()],
             settings=UserSettings(values={}))
            final_dir = spec.requests[0].output_manager.layout.ef_dir
            final_dir.parent.mkdir(parents=True, exist_ok=True)
            final_dir.write_text("user file", encoding="utf-8")

            def fake_run(*, output_manager, **_kwargs):
                output_manager.prepare()

            with patch(
                "pipeline_engine.execution.run_service.run_pipelines_to_output",
                side_effect=fake_run,
            ):
                result = execute_run(spec)

            self.assertEqual(1, len(result.failures))
            self.assertEqual("user file", final_dir.read_text(encoding="utf-8"))

    def test_hidden_pipeline_cannot_be_selected_directly(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            holo = _write_input(Path(temp_dir))
            with self.assertRaisesRegex(ValueError, "hidden"):
                resolve_run_spec(
                    input_paths=[holo],
                    target_names=["sample"],
                    pipelines=[_descriptor(visibility="hidden")],
                 settings=UserSettings(values={}))

    def test_hidden_pipeline_can_satisfy_visible_target_dependency(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            holo = _write_input(Path(temp_dir))
            hidden = PipelineDescriptor(
                name="preparation",
                description="hidden preparation",
                available=True,
                visibility="hidden",
                dag_produces=("prepared",),
                pipeline_factory=_NoopPipeline,
            )
            visible = _descriptor()
            visible.dag_requires = ("prepared",)

            spec = resolve_run_spec(
                input_paths=[holo],
                target_names=["sample"],
                pipelines=[hidden, visible],
             settings=UserSettings(values={}))

            self.assertEqual(("preparation", "sample"), spec.plan.names)

    def test_band_ratio_calibration_is_validated_and_stored(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            holo = _write_input(Path(temp_dir))
            spec = resolve_run_spec(input_paths=[holo], target_names=["sample"],
                                    pipelines=[_descriptor()], settings=UserSettings(values={'band_ratio_frequency_scale_hz': 2.5}))
            self.assertEqual(2.5, spec.settings.band_ratio_frequency_scale_hz)
            with self.assertRaisesRegex(ValueError, "band_ratio_frequency_scale_hz"):
                resolve_run_spec(input_paths=[holo], target_names=["sample"],
                                 pipelines=[_descriptor()], settings=UserSettings(values={'band_ratio_frequency_scale_hz': 0.0}))

    def test_gui_reads_band_ratio_calibration(self) -> None:
        from input_output.runs.layout import HoloRunLayout

        with tempfile.TemporaryDirectory() as temp_dir:
            holo = _write_input(Path(temp_dir))
            progress_controller = SimpleNamespace(reset_run_log=Mock())
            settings = UserSettings(path=Path(temp_dir) / "settings.json")
            settings.update({
                "band_ratio_frequency_scale_hz": 3.0,
                "velocity_estimation_method": "bandratio",
                "band_limited_harmonics": 7,
                "copy_hd_passthrough": True,
                "input_backend": "direct",
                "input_unknown_transport": "coordinator",
                "number_of_radii_in_half_diagonal": 16,
            })
            app = SimpleNamespace(
                input_controller=SimpleNamespace(
                    run_snapshot=Mock(return_value=((HoloRunLayout.from_holo(holo).inspect_inputs(),), False, 0))
                ),
                pipeline_library_controller=SimpleNamespace(
                    selected_target_pipeline_names=Mock(return_value=["sample"]),
                    selected_pipeline_options=Mock(return_value={}),
                ),
                pipeline_catalog={"sample": _descriptor()},
                settings=settings,
                progress_controller=progress_controller,
                ui_services=SimpleNamespace(dialogs=Mock()),
            )
            controller = RunController.__new__(RunController)
            controller.app = app

            options = controller._collect_run_options()
            assert options is not None
            spec = resolve_run_spec(**options)

            self.assertIsNotNone(spec)
            assert spec is not None
            self.assertEqual("bandratio", spec.settings.velocity_estimation_method)
            self.assertEqual(3.0, spec.settings.band_ratio_frequency_scale_hz)
            self.assertEqual(7, spec.settings.band_limited_harmonics)
            self.assertTrue(spec.settings.copy_hd_passthrough)

            self.assertEqual(spec.settings.input_backend, "direct")
            self.assertEqual(spec.settings.input_unknown_transport, "coordinator")
            self.assertEqual(spec.settings.number_of_radii_in_half_diagonal, 16)


            progress_controller.reset_run_log.assert_called_once()

    def test_radius_count_is_validated_before_execution(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            holo = _write_input(Path(temp_dir))
            for value in (None, 0, -1, 2.5, True, "32"):
                with self.subTest(value=value), self.assertRaisesRegex(
                    ValueError, "number_of_radii_in_half_diagonal",
                ):
                    resolve_run_spec(
                        input_paths=[holo], target_names=["sample"], pipelines=[_descriptor()],
                        settings=UserSettings(values={'number_of_radii_in_half_diagonal': value}),
                    )
    def test_shared_harmonic_setting_reaches_runtime_provenance(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            holo = _write_input(Path(temp_dir))
            spec = resolve_run_spec(
                input_paths=[holo], target_names=["sample"], pipelines=[_descriptor()],
                settings=UserSettings(values={'band_limited_harmonics': 5}),
            )
            result = execute_run(spec)
            self.assertTrue(result.succeeded, result.failures)
            with h5py.File(result.outputs[0], "r") as output:
                self.assertEqual(5, output.attrs["band_limited_harmonics"])

    def test_pipeline_options_default_validate_and_preserve_empty_selection(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            holo = _write_input(Path(temp_dir))
            descriptor = _descriptor()
            descriptor.options = (
                PipelineOption("default", "Default"),
                PipelineOption("opt_in", "Opt in", default_enabled=False),
            )

            default_spec = resolve_run_spec(
                input_paths=[holo],
                target_names=["sample"],
                pipelines=[descriptor],
             settings=UserSettings(values={}))
            empty_spec = resolve_run_spec(
                input_paths=[holo],
                target_names=["sample"],
                pipelines=[descriptor],
                pipeline_options={"sample": ()},
             settings=UserSettings(values={}))

            self.assertEqual(("default",), default_spec.pipeline_options["sample"])
            self.assertEqual((), empty_spec.pipeline_options["sample"])
            result = execute_run(empty_spec)
            self.assertTrue(result.succeeded)
            with h5py.File(result.outputs[0], "r") as output_h5:
                self.assertEqual(
                    {"sample": []},
                    json.loads(output_h5.attrs["pipeline_options"]),
                )
            with self.assertRaisesRegex(ValueError, "Unknown option"):
                resolve_run_spec(
                    input_paths=[holo],
                    target_names=["sample"],
                    pipelines=[descriptor],
                    pipeline_options={"sample": ("missing",)},
                 settings=UserSettings(values={}))

    def test_pipeline_option_settings_are_normalized_and_persisted(self) -> None:
        options = {
            "velocity_analysis": (
                PipelineOption("segments", "Segments"),
                PipelineOption("quadrants", "Quadrants"),
            )
        }
        normalized, changed = normalize_pipeline_options(
            options,
            {
                "velocity_analysis": {"segments": False, "removed": True},
                "removed_pipeline": {"old": True},
            },
        )

        self.assertTrue(changed)
        self.assertEqual(
            {"velocity_analysis": {"segments": False, "quadrants": True}},
            normalized,
        )

        with tempfile.TemporaryDirectory() as temp_dir:
            store = UserSettings(
                path=Path(temp_dir) / "settings.json",
                default_template_path=None,
            )
            store.pipeline_options.replace(normalized)
            store.save()
            self.assertEqual(normalized, store.pipeline_options)

    def test_duplicate_output_destinations_are_rejected_before_execution(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            holo = _write_input(Path(temp_dir))
            with self.assertRaisesRegex(ValueError, "same EyeFlow output"):
                resolve_run_spec(
                    input_paths=[holo, holo],
                    target_names=["sample"],
                    pipelines=[_descriptor()],
                 settings=UserSettings(values={}))

    def test_runtime_records_run_and_velocity_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            holo = _write_input(Path(temp_dir))
            spec = resolve_run_spec(
                input_paths=[holo],
                target_names=["sample"],
                pipelines=[_descriptor()],
             settings=UserSettings(values={}))

            result = execute_run(spec)

            self.assertTrue(result.succeeded)
            output_dir = spec.requests[0].output_manager.layout.ef_dir
            self.assertEqual([], list(output_dir.rglob("*version.txt")))
            with h5py.File(result.outputs[0], "r") as output_h5:
                self.assertEqual(["sample"], list(output_h5.attrs["pipeline_targets"]))
                self.assertEqual({}, json.loads(output_h5.attrs["pipeline_options"]))
                self.assertEqual(
                    ["doppler_moments", "frequency_bands"],
                    list(output_h5.attrs["velocity_estimation_methods"]),
                )
                self.assertEqual(
                    "physical_velocity",
                    output_h5.attrs["velocity_quantity"],
                )
                self.assertEqual("mm/s", output_h5.attrs["velocity_unit"])

    def test_dual_workflow_request_is_recorded_in_output_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            spec = resolve_run_spec(input_paths=[_write_input(Path(temp_dir))],
                                    target_names=["sample"], pipelines=[_descriptor()],
                                    settings=UserSettings(values={'band_ratio_frequency_scale_hz': 2.5}))
            result = execute_run(spec)
            self.assertTrue(result.succeeded)
            with h5py.File(result.outputs[0], "r") as output:
                self.assertNotIn("velocity_estimation_method", output.attrs)
                self.assertEqual(["doppler_moments", "frequency_bands"],
                                 list(output.attrs["velocity_estimation_methods"]))
                self.assertEqual(2.5, output.attrs["band_ratio_frequency_scale_hz"])

    def test_cli_reports_zip_creation_failure_with_nonzero_status(self) -> None:
        import cli

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            holo = _write_input(root / "input")
            pipelines_file = root / "pipelines.txt"
            pipelines_file.write_text("sample\n", encoding="utf-8")
            output_root = root / "output"
            registry = {"sample": _descriptor()}

            with (
                patch("cli._build_pipeline_registry", return_value=registry),
                patch("cli._zip_output_dir", side_effect=OSError("zip failed")),
                redirect_stdout(StringIO()),
                redirect_stderr(StringIO()),
            ):
                status = cli.run_cli(
                    holo,
                    pipelines_file,
                    output_root,
                    zip_outputs=True,
                )

            self.assertEqual(1, status)

    def test_cli_uses_enabled_settings_and_source_adjacent_output_defaults(self) -> None:
        import cli

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            holo = _write_input(root / "input")
            store = UserSettings(
                path=root / "settings.json",
                default_template_path=None,
            )
            store.save(
                {
                    "pipeline_visibility": {"sample": True},
                    "band_ratio_frequency_scale_hz": 4.0,
                    "velocity_estimation_method": "bandratio",
                }
            )
            # CLI must use the shared dataset, including edits not yet persisted.
            store.band_ratio_frequency_scale_hz = 6.0

            with (
                patch(
                    "cli._build_pipeline_registry",
                    return_value={"sample": _descriptor()},
                ),
                patch("cli.user_settings", store),
                redirect_stdout(StringIO()),
                redirect_stderr(StringIO()),
            ):
                status = cli.run_cli(holo)

            expected = root / "input" / "scan" / "scan_EF" / "h5" / "scan_EF.h5"
            self.assertEqual(0, status)
            self.assertTrue(expected.is_file())
            with h5py.File(expected, "r") as output_h5:
                self.assertEqual(
                    ["frequency_bands"],
                    list(output_h5.attrs["velocity_estimation_methods"]),
                )
                self.assertEqual(
                    6.0,
                    output_h5.attrs["band_ratio_frequency_scale_hz"],
                )

    def test_cli_requires_argument_when_no_pipeline_is_enabled(self) -> None:
        import cli

        with tempfile.TemporaryDirectory() as temp_dir:
            store = UserSettings(
                path=Path(temp_dir) / "settings.json",
                default_template_path=None,
            )
            store.save({"pipeline_visibility": {"sample": False}})

            with (
                patch("cli.user_settings", store),
                patch("cli._build_pipeline_registry", return_value={"sample": _descriptor()}),
                self.assertRaisesRegex(ValueError, "provide --pipelines"),
            ):
                cli.run_cli(Path(temp_dir))

    def test_zip_input_default_output_survives_temporary_extraction(self) -> None:
        import cli

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            payload = root / "payload"
            _write_input(payload)
            archive_path = root / "input.zip"
            with zipfile.ZipFile(archive_path, "w") as archive:
                for path in sorted(payload.rglob("*")):
                    if path.is_file():
                        archive.write(path, path.relative_to(payload))
            pipelines_file = root / "pipelines.txt"
            pipelines_file.write_text("sample\n", encoding="utf-8")

            with (
                patch(
                    "cli._build_pipeline_registry",
                    return_value={"sample": _descriptor()},
                ),
                redirect_stdout(StringIO()),
                redirect_stderr(StringIO()),
            ):
                status = cli.run_cli(archive_path, pipelines_file=pipelines_file)

            expected = root / "scan" / "scan_EF" / "h5" / "scan_EF.h5"
            self.assertEqual(0, status)
            self.assertTrue(expected.is_file())

    def test_zip_creation_failure_preserves_previous_archive(self) -> None:
        import cli

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            source = root / "source"
            source.mkdir()
            (source / "result.txt").write_text("result", encoding="utf-8")
            archive = root / "outputs.zip"
            archive.write_text("previous", encoding="utf-8")

            with patch("input_output.archives.zip_archive.create_zip_from_tree", side_effect=OSError("zip failed")):
                with self.assertRaisesRegex(OSError, "zip failed"):
                    cli._zip_output_dir(source, archive)

            self.assertEqual("previous", archive.read_text(encoding="utf-8"))
            self.assertFalse(list(root.glob(".*eyeflow-staging-*")))

    def test_cli_single_acquisition_zip_prefixes_default_and_custom_names_once(self) -> None:
        import cli

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            holo = _write_input(root / "input")
            pipelines_file = root / "pipelines.txt"
            pipelines_file.write_text("sample\n", encoding="utf-8")
            store = UserSettings(path=root / "settings.json", default_template_path=None)
            for filename in ("outputs.zip", "scan_outputs.zip", "custom"):
                with self.subTest(filename=filename):
                    output_root = root / filename
                    with (
                        patch("cli._build_pipeline_registry", return_value={"sample": _descriptor()}),
                        patch("cli.user_settings", store),
                        redirect_stdout(StringIO()),
                        redirect_stderr(StringIO()),
                    ):
                        status = cli.run_cli(holo, pipelines_file, output_root,
                                             zip_outputs=True, zip_name=filename)
                    self.assertEqual(0, status)
                    expected_name = "scan_custom.zip" if filename == "custom" else "scan_outputs.zip"
                    self.assertEqual([expected_name], [path.name for path in output_root.iterdir()])
                    with zipfile.ZipFile(output_root / expected_name) as archive:
                        self.assertTrue(archive.namelist())
                        self.assertTrue(all(Path(name).name.startswith("scan_")
                                            for name in archive.namelist()))

    def test_recursive_folder_expansion_is_sorted(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            second = root / "b" / "second.holo"
            first = root / "a" / "first.holo"
            second.parent.mkdir()
            first.parent.mkdir()
            second.write_text("holo", encoding="utf-8")
            first.write_text("holo", encoding="utf-8")

            with expand_run_inputs(root) as expanded:
                self.assertEqual(
                    (Path("a/first.holo"), Path("b/second.holo")),
                    tuple(path.relative_to(expanded.batch_root) for path in expanded.paths),
                )
                self.assertEqual(root.resolve(), expanded.batch_root)

    def test_zip_extraction_rejects_parent_traversal(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            archive_path = Path(temp_dir) / "unsafe.zip"
            with zipfile.ZipFile(archive_path, "w") as archive:
                archive.writestr("../escaped.txt", "unsafe")

            with self.assertRaisesRegex(ValueError, "Unsafe ZIP"):
                with extracted_zip_tree(archive_path):
                    pass


if __name__ == "__main__":
    unittest.main()


def test_batch_reuses_validated_source_paths_without_remote_rediscovery(tmp_path):
    from input_output.runs.layout import HoloRunLayout
    holo = _write_input(tmp_path)
    spec = resolve_run_spec(input_paths=[holo], target_names=["sample"], pipelines=[_descriptor()], settings=UserSettings(values={}))
    assert spec.requests[0].hd_h5.name == "scan_HD_output.h5"
    messages = []
    with (patch.object(HoloRunLayout, "_h5_files", side_effect=AssertionError("repeated remote discovery")),
          Logger.capture_messages(messages.append)):
        result = execute_run(spec)
    assert result.succeeded
    for stage in ("batch_resources", "output_directory_reset", "runtime_setup", "product_storage", "plan_graph_construction"):
        assert any(f"stage=run/{stage}" in message for message in messages)
