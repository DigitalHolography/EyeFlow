"""Local input replay, real processes, partial results and final-only publication."""

from app_settings import UserSettings

import json
import multiprocessing
from dataclasses import replace
from pathlib import Path
from time import monotonic, sleep
from types import SimpleNamespace
from unittest.mock import Mock

import h5py
import numpy as np
import pytest
from runtime_process_fixtures import PROCESS_DESCRIPTOR

from input_output.output_manager import OutputManager, OutputType
from input_output.runs.layout import HoloRunLayout
from pipeline_engine.planning.base import ExecutionVariant, PipelineDescriptor
from pipeline_engine.io.input.service import InputService, InputPolicy
from pipeline_engine.output.output_model import OutputModel
from pipeline_engine.resources import ResourceBudget
from pipeline_engine.execution.runtime import PipelineRunError, run_pipelines_to_output
from pipeline_engine.data.storage import ArrayReference, ProductStorage
from scratch_location import is_local_path
from utils.logger import Logger


def descriptor(name, run, requires=(), **kwargs):
    return PipelineDescriptor(
        name,
        name,
        True,
        dag_requires=requires,
        pipeline_factory=lambda: SimpleNamespace(name=name, run=run, source_path=__file__),
        **kwargs,
    )


@pytest.mark.parametrize("producer_status", [None, "pending", "running", "succeeded", "partial", "failed", "skipped"])
def test_prefetch_eligibility_agrees_with_dependency_dispatch_and_transitive_skips(producer_status):
    from pipeline_engine.execution.scheduler import CoordinatorScheduler
    from pipeline_engine.planning.dag import PipelineDAG
    from pipeline_engine.product_exchange import ProductExchangeRegistry

    producer = descriptor("producer", lambda ctx: None, execution_mode="process")
    consumer = descriptor("consumer", lambda ctx: None, ("producer",), execution_mode="process")
    descendant = descriptor("descendant", lambda ctx: None, ("consumer",), execution_mode="process")
    # Deliberately reverse the dependency order: eligibility is a closure, not
    # a traversal that depends on the caller having sorted the descriptors.
    pipelines = (descendant, consumer, producer)
    starts, eligibility = [], []
    scheduler = CoordinatorScheduler(
        pipelines=pipelines, dag=PipelineDAG(pipelines), options={},
        executor=SimpleNamespace(start=lambda pipeline: starts.append(pipeline.name) or True),
        statuses={"producer": producer_status}, failures={}, skips={},
        registry=ProductExchangeRegistry(), on_input_eligibility=eligibility.append,
    )
    scheduler.pending.remove(producer)
    terminal = producer_status in {"succeeded", "partial", "failed", "skipped"}
    if terminal:
        scheduler.completed.add("producer")
    scheduler._refresh_input_eligibility()
    if producer_status in {"partial", "failed", "skipped"}:
        assert eligibility == [()]
    else:
        assert set(eligibility[0]) == ({"consumer", "descendant"} if terminal else
                                       {"producer", "consumer", "descendant"})
    # Process dispatch must make the same distinction between a waiting producer,
    # a successful one and a terminal producer that cannot satisfy this edge.
    scheduler._start_processes()
    scheduler._start_processes()
    assert starts == (["consumer"] if producer_status == "succeeded" else [])
    if producer_status in {"partial", "failed", "skipped"}:
        assert scheduler.statuses["consumer"] == scheduler.statuses["descendant"] == "skipped"


@pytest.mark.parametrize("producer_status", ["partial", "failed", "skipped", "succeeded"])
@pytest.mark.parametrize("variant", [False, True])
def test_coordinator_dependency_dispatch_uses_the_prefetch_availability_policy(monkeypatch, producer_status, variant):
    from pipeline_engine.execution import runtime
    from pipeline_engine.execution.invocation import InvocationEnvironment, PipelineInvocation
    from pipeline_engine.execution.protocol import InvocationOutcome
    from pipeline_engine.execution.suspension import run_to_completion

    calls = []

    def run_pipeline(pipeline, invocation):
        calls.append(pipeline.name)
        yield from ()
        return InvocationOutcome(pipeline.name)

    monkeypatch.setattr(runtime, "_pipeline_steps", run_pipeline)
    pipeline = descriptor("consumer", lambda ctx: None, ("producer",), run_once=True)
    status = runtime._ExecutionStatus(shared_status={"producer": producer_status})
    executor = SimpleNamespace(
        invocation_id=lambda pipeline, *args: pipeline.name,
        product_inputs=lambda *args, **kwargs: {},
        acceptance=SimpleNamespace(accept_local=lambda *args: None, finalize=lambda *args: None),
    )
    invocation = PipelineInvocation(
        environment=Mock(spec=InvocationEnvironment, background_artifacts=None),
        output_manager=Mock(spec=OutputManager),
        variables={},
    )
    if variant:
        status.execution_variants = [ExecutionVariant(
            name="moments", state={}, output_namespace="ProcessingMoments",
            artifact_namespace="moments", provenance={}, artifact_suffix="moments",
        )]
        # A branch failure overrides a successful shared ancestor.
        status.shared_status["producer"] = "succeeded"
        status.branch_status["moments"] = {"producer": producer_status}
        succeeded = run_to_completion(runtime._run_variant_pipeline(
            pipeline, ("producer",), invocation, status, executor,
        ))
        if succeeded:
            invocation.output_manager.for_artifact_namespace.assert_called_once_with(
                "moments", suffix="moments",
            )
        outcomes = status.branch_status["moments"]
    else:
        succeeded = run_to_completion(runtime._run_shared_pipeline(
            pipeline, ("producer",), invocation, None, status, executor,
        ))
        outcomes = status.shared_status
    assert succeeded == (producer_status == "succeeded")
    assert calls == (["consumer"] if succeeded else [])
    assert outcomes["consumer"] == ("succeeded" if succeeded else "skipped")


@pytest.mark.parametrize("producer_status", ["partial", "failed", "skipped"])
def test_accepted_product_consumers_remain_eligible_after_producer_failure(producer_status):
    from pipeline_engine.execution.scheduler import CoordinatorScheduler
    from pipeline_engine.planning.dag import PipelineDAG
    from pipeline_engine.product_exchange import PipelineInvocationId, ProductId, ProductRequirement, ProductExchangeRegistry
    from pipeline_engine.stage_graph import ProductSpec, StageGraph, StageSpec

    graph = StageGraph((StageSpec("produce", lambda ctx: None, products=(ProductSpec("value", exposed=True),)),))
    producer = descriptor("producer", lambda ctx: graph, graph_factory=lambda **kwargs: graph)
    consumer = descriptor("consumer", lambda ctx: None, execution_mode="process", product_requires=(
        ProductRequirement(alias="input", producer_pipeline="producer", product="value"),
    ))
    registry = ProductExchangeRegistry()
    registry.register_invocation(PipelineInvocationId("run", "consumer"))
    product = ProductId(PipelineInvocationId("run", "producer"), "value")
    registry.declare(product)
    registry.accept(product, "accepted immutable handle", "commit")
    starts, eligibility = [], []
    scheduler = CoordinatorScheduler(
        pipelines=(producer, consumer), dag=PipelineDAG((producer, consumer)), options={},
        executor=SimpleNamespace(start=lambda pipeline: starts.append(pipeline.name) or True),
        statuses={"producer": producer_status}, failures={}, skips={}, registry=registry,
        on_input_eligibility=eligibility.append,
    )
    scheduler.pending.remove(producer)
    scheduler.completed.add("producer")
    scheduler._refresh_input_eligibility()
    assert eligibility == [("consumer",)]
    scheduler._start_processes()
    assert starts == ["consumer"] and scheduler.statuses["consumer"] == "running"


def test_source_is_staged_once_and_replayed_read_only(tmp_path):
    source_path = tmp_path / "source.h5"
    original = np.arange(128 * 256, dtype=np.float32).reshape(128, 256)
    with h5py.File(source_path, "w") as source:
        source["video"] = original
        source["video_alias"] = source["video"]
        source["z_group/video"] = source["video"]
        source["unrequested"] = original
    with h5py.File(source_path) as source, ProductStorage() as storage:
        service = InputService({"hd": source}, storage, multiprocessing.get_context("spawn"),
                               policy=InputPolicy(input_backend="replay"))
        first, second = service.client(), service.client()
        try:
            a, b = service.files(first)["hd"], service.files(second)["hd"]
            np.testing.assert_array_equal(a["video"][1:3], original[1:3])
            np.testing.assert_array_equal(b["video"][:], original)
            np.testing.assert_array_equal(b["video_alias"][:], original)
            np.testing.assert_array_equal(b["z_group"]["/video"][:], original)
            assert b["video"].id == b["video_alias"].id
            assert service.source_reads == {("hd", "video"): 1}
            assert isinstance(service.cache[("hd", "video")], ArrayReference)
            assert not b["video"][:].flags.writeable
            assert is_local_path(storage.directory)
            assert all(path.suffix != ".tmp" for path in storage.directory.iterdir())
        finally:
            first.close()
            second.close()
            service.close()


@pytest.mark.usefixtures("inline_output_service")
def test_output_journal_preserves_commits_without_reverting_other_paths(tmp_path):
    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "result.h5")
        with pytest.raises(ValueError), model.checkpoint() as checkpoint:
            model.create_dataset("Committed/value", data=np.array([1, 2]))
            checkpoint.commit(("Committed/value",))
            model.create_dataset("Unfinished/value", data=99)
            raise ValueError("late failure")
        assert "Committed/value" in model
        assert "Unfinished" not in model
        assert not Path(model.filename).exists()
        model.publish()
        with h5py.File(model.filename) as output:
            np.testing.assert_array_equal(output["Committed/value"][:], [1, 2])


@pytest.mark.usefixtures("inline_output_service")
def test_reports_read_the_assembled_view_before_publication(tmp_path):
    from input_output.schema import EyeFlowOutputPaths
    from input_output.writers.h5_output import PipelineH5Output
    from pipelines.pdf_report.data import extract_report_data

    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "future.h5")
        output = PipelineH5Output(model, processing_root="ProcessingMoments")
        output.write(
            EyeFlowOutputPaths.active().artery_per_beat_filtered.velocity_signal,
            np.array([[1.0, 3.0]], dtype=np.float32),
            unit="mm/s",
        )
        report = extract_report_data(output, include_bvr=False)
        assert report.parameters["Average_Arterial_Velocity"] == {
            "value": 2.0, "unit": "mm/s",
        }
        assert not Path(model.filename).exists()


@pytest.mark.usefixtures("inline_output_service")
def test_final_serialization_preserves_sparse_and_same_file_virtual_storage(tmp_path):
    from input_output.schema.output_payload import DatasetValue
    from input_output.writers.h5_output import PipelineH5Output

    unique = np.arange(9 * 2048, dtype=np.float32).reshape(9, 2048)
    unique[2] = np.nan
    values = np.concatenate([unique, unique[-2:0:-1]])
    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "final.h5")
        PipelineH5Output(model).write_many(
            {
                "FFT": DatasetValue(
                    values,
                    {"unit": "mm/s"},
                    {
                        "mirror_fft_axis": 0,
                        "sparse_nan_chunks": True,
                        "chunks": (1, 2048),
                        "compression": "gzip",
                    },
                )
            }
        )
        model.publish()
        with h5py.File(model.filename) as output:
            assert output["FFT"].is_virtual
            assert all(source.file_name == "." for source in output["FFT"].virtual_sources())
            np.testing.assert_array_equal(output["FFT"][:], values)
            assert output["FFT"].attrs["unit"] == "mm/s"


@pytest.mark.parametrize("crash", [False, True])
@pytest.mark.usefixtures("inline_output_service")
def test_spawn_overlaps_independent_work_and_keeps_partial_results(tmp_path, crash):
    preferences = UserSettings(values={
        "band_ratio_frequency_scale_hz": 7.5,
        "band_limited_harmonics": 5,
        "number_of_radii_in_half_diagonal": 20,
    })
    source_path = tmp_path / "HD.h5"
    marker = str(tmp_path / "continue")
    values = np.ones((8, 64, 64), dtype=np.float32)
    with h5py.File(source_path, "w") as source:
        source["moment0"] = values
        source.attrs["marker"] = marker
        source.attrs["crash"] = crash
    manager = OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo"))
    log_messages = []
    Logger.configure(on_log=log_messages.append)

    def initial_state(ctx):
        ctx.state.set("from_main", 5)

    def independent(ctx):
        assert ctx.settings.band_ratio_frequency_scale_hz == 7.5
        preferences.band_ratio_frequency_scale_hz = 99
        deadline = monotonic() + 20
        while not Path(marker + "-started").exists():
            assert monotonic() < deadline, "Process did not start concurrently"
            sleep(0.01)
        assert any(
            "Process fixture source is ready." in message
            for message in log_messages
        ), "Worker logs were not forwarded while the process was still running"
        assert not manager.path_for(OutputType.H5).exists()
        # Same source, different slice: the input service must reuse local data.
        np.testing.assert_array_equal(ctx.inputs.hd.dataset("moment0")[0], values[0])
        ctx.state.set("from_main", 11)
        Path(marker).write_text("continue")
        return {"Main/value": 11}

    def downstream(ctx):
        assert ctx.state.get("from_main") == 11
        return {"Main/downstream": 12}

    def final_consumer(ctx):
        assert ctx.state.get("from_main") == 11, "Worker overwrote newer coordinator state"
        assert ctx.state.get("from_worker") == 7

    budget = ResourceBudget(cpu_threads=4, memory_bytes=512 * 2**20)
    try:
        with budget.activate(), pytest.raises(PipelineRunError):
            run_pipelines_to_output(
                output_manager=manager,
                pipelines=[
                    descriptor("initial", initial_state),
                    replace(PROCESS_DESCRIPTOR, dag_requires=("initial",)),
                    descriptor("independent", independent, ("initial",)),
                    descriptor("downstream", downstream, ("independent",)),
                    descriptor(
                        "final", final_consumer, ("independent",), wait_for_artifacts=True
                    ),
                ],
                holodoppler_h5=source_path,
                dopplerview_h5=None,
                settings=preferences,
            )
    finally:
        Logger.reset_current()
    with h5py.File(manager.path_for(OutputType.H5)) as output:
        np.testing.assert_array_equal(output["Worker/video"][:], values + 2)
        assert output["Main/value"][()] == 11
        assert output["Main/downstream"][()] == 12
        statuses = json.loads(output.attrs["pipeline_status"])
        assert statuses["shared"]["process_fixture"] == "failed"
        if not crash:
            assert output["Worker/independent"][0] == 17
            assert (
                manager.path_for(OutputType.PNG, "worker.png").read_bytes() == b"fixture artifact"
            )
    assert budget.cpu_used == 0
    assert sum(budget.used.values()) == 0


def test_resource_admission_shares_worker_memory_account():
    mib = 2**20
    budget = ResourceBudget(cpu_threads=2, memory_bytes=100 * mib)
    worker = budget.memory_account()
    assert worker.reserve_memory(60 * mib)
    assert not budget.reserve_memory(50 * mib, "transient")
    assert budget.used["retained"] == 60 * mib
    worker.release_memory(60 * mib)
    assert budget.try_acquire(2, 90 * mib)
    assert not budget.try_acquire(1)
    budget.release(2, 90 * mib)
    assert sum(budget.used.values()) == 0


def test_resource_admission_counts_unreserved_process_tree_rss():
    mib = 2**20
    budget = ResourceBudget(cpu_threads=2, memory_bytes=100 * mib)
    worker = budget.memory_account()
    with budget._observed_rss.get_lock():
        budget._observed_rss.value = budget._baseline_rss + 65 * mib
    assert worker.reserve_memory(10 * mib)
    assert not worker.reserve_memory(10 * mib + 1)
    worker.release_memory(10 * mib)


def test_coordinator_uses_remaining_cpu_slots_instead_of_waiting_for_all():
    from runtime_limits import thread_allowance

    budget = ResourceBudget(cpu_threads=4, memory_bytes=1024)
    assert budget.try_acquire(3)
    with budget.compute(4):
        assert thread_allowance() == 1
        assert budget.cpu_used == 4
    assert budget.cpu_used == 3
    budget.release(3)


@pytest.mark.usefixtures("inline_output_service")
def test_failed_final_serialization_does_not_report_a_missing_output(tmp_path, monkeypatch):
    from test_run_service import _write_input

    from pipeline_engine.execution.run_service import execute_run, resolve_run_spec

    holo = _write_input(tmp_path)
    spec = resolve_run_spec(
        input_paths=[holo],
        target_names=["producer"],
        pipelines=[descriptor("producer", lambda ctx: {"value": 1})],
     settings=UserSettings(values={}))

    def fail_publish(self, local):
        raise OSError("destination unavailable")

    monkeypatch.setattr("input_output.writers.h5_publication.OutputPublisher.publish", fail_publish)
    result = execute_run(spec)
    assert not result.outputs
    assert len(result.failures) == 1
    assert "destination unavailable" in result.failures[0].message


def test_native_initialization_failure_releases_compute_reservations(monkeypatch):
    budget = ResourceBudget(cpu_threads=2, memory_bytes=1024)

    def fail_native(count):
        raise RuntimeError("native initialization failed")

    monkeypatch.setattr("pipeline_engine.resources.configure_native_threads", fail_native)
    with pytest.raises(RuntimeError, match="native initialization failed"), budget.activate():
        pass
    assert budget.cpu_used == 0
    assert sum(budget.used.values()) == 0


@pytest.mark.usefixtures("inline_output_service")
def test_spawn_preparation_failure_keeps_independent_products(tmp_path, monkeypatch):
    from pipeline_engine.execution.process_executor import ProcessExecutor

    def fail_launch(self, pipeline, threads, memory):
        raise OSError("cannot prepare worker")

    monkeypatch.setattr(ProcessExecutor, "_launch", fail_launch)
    manager = OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo"))
    budget = ResourceBudget(cpu_threads=4, memory_bytes=512 * 2**20)
    with budget.activate(), pytest.raises(PipelineRunError, match="cannot prepare worker"):
        run_pipelines_to_output(
            output_manager=manager,
            pipelines=[PROCESS_DESCRIPTOR, descriptor("safe", lambda ctx: {"safe": 17})],
            holodoppler_h5=None,
            dopplerview_h5=None,
         settings=UserSettings(values={}))
    with h5py.File(manager.path_for(OutputType.H5)) as output:
        assert output["safe"][()] == 17
    assert budget.cpu_used == 0
    assert sum(budget.used.values()) == 0


@pytest.mark.parametrize("missing_artery", [False, True])
@pytest.mark.usefixtures("inline_output_service")
def test_production_displacement_uses_local_process_inputs_and_publishes_videos(
    tmp_path, missing_artery
):
    from input_output.schema.doppler_view import DV_ARTERY_MASK_PATH, DV_VEIN_MASK_PATH
    from pipelines import load_pipeline_catalog

    pipelines, _ = load_pipeline_catalog()
    displacement = next(p for p in pipelines if p.name == "displacement_map")
    hd_path, dv_path = tmp_path / "HD.h5", tmp_path / "DV.h5"
    y, x = np.mgrid[:32, :32]
    image = np.exp(-((x - 16) ** 2 + (y - 16) ** 2) / 30).astype(np.float32)
    with h5py.File(hd_path, "w") as hd:
        hd["moment0"] = np.stack([image, np.roll(image, 1, axis=1)])
    with h5py.File(dv_path, "w") as dv:
        mask = np.zeros((32, 32), dtype=np.uint8)
        mask[12:20, 12:20] = 1
        if not missing_artery:
            dv[DV_ARTERY_MASK_PATH] = mask
        dv[DV_VEIN_MASK_PATH] = mask
    manager = OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo"))
    with ResourceBudget(cpu_threads=4, memory_bytes=512 * 2**20).activate():
        run_pipelines_to_output(
            output_manager=manager,
            pipelines=[displacement],
            holodoppler_h5=hd_path,
            dopplerview_h5=dv_path,
            settings=UserSettings(values={'copy_hd_passthrough': False}),
        )
    videos = list(manager.dir_for(OutputType.AVI).rglob("*.avi"))
    assert len(videos) == (1 if missing_artery else 2)
    assert all(video.stat().st_size > 0 for video in videos)
    with h5py.File(manager.path_for(OutputType.H5)) as output:
        statuses = json.loads(output.attrs["stage_status"])["displacement_map"]
        assert statuses == {
            "reference": "succeeded",
            "prepare": "succeeded",
            "artery": "skipped" if missing_artery else "succeeded",
            "vein": "succeeded",
            "artery_video": "skipped" if missing_artery else "succeeded",
            "vein_video": "succeeded",
            "finalize": "succeeded",
        }
