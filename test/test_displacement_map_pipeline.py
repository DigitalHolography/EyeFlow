"""Tests for displacement-map inputs, runtime field state, and video artifacts."""

from __future__ import annotations

from app_settings import UserSettings

import json
import struct
import tempfile
import unittest
from io import BytesIO
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import h5py
import numpy as np
import pytest
from PIL import Image

from calculations.temporal_reference import compute_mean_reference
from input_output.readers.frame_sequences import FrameSequence
from input_output.runs.layout import HoloRunLayout
from input_output.output_manager import OutputManager, OutputType
from input_output.readers.h5 import PipelineInputSource, RawH5SourceReader
from input_output.schema import HolodopplerSource
from input_output.writers.magnitude_avi import write_magnitude_avi
from pipeline_engine import PipelineDescriptor, PipelineInputs
from pipeline_engine.data.storage import ProductStorage
from pipeline_engine.output.output_model import OutputModel
from pipeline_engine.execution.invocation import (
    InvocationEnvironment, PipelineInvocation, _run_pipeline_descriptor,
)
from pipeline_engine.execution.protocol import InvocationSettings
from data_manager import DataManager
from pipelines.displacement_map import registration
from pipelines.displacement_map.logging import logged_stage
from pipelines.displacement_map.runner import (
    ARTERY_MASK_PATH,
    LABELED_VESSELS_PATH,
    MAGNITUDE_VIDEO_FILENAME,
    VEIN_MASK_PATH,
    VESSEL_MASK_PATH,
    DisplacementMapPipelineConfig,
    resolve_retina_mask,
    resolve_retina_masks,
    run_displacement_map,
)
from utils.logger import Logger


def test_displacement_stage_logging_is_timed_without_percentage_updates() -> None:
    messages = []

    with Logger.capture_messages(messages.append), logged_stage(
        "displacement registration", frames=2,
    ):
        pass

    assert messages[0] == "Starting displacement registration (2 frames)..."
    assert messages[1].startswith("Completed displacement registration in ")
    assert not any("%" in message for message in messages)


class DisplacementRegistrationTests(unittest.TestCase):
    @unittest.skipIf(
        registration.cv2 is None or registration.sitk is None,
        "OpenCV and SimpleITK are optional pipeline dependencies.",
    )
    def test_identical_frames_produce_a_finite_zero_field(self) -> None:
        y, x = np.mgrid[:16, :16]
        image = np.exp(-((x - 8) ** 2 + (y - 8) ** 2) / 20).astype(np.float32)

        field, metric = registration.estimate_registration_field(
            fixed_full=image,
            moving_full=image,
            mask_soft_full=np.ones_like(image),
            initial_full=None,
            method="symmetric_forces_demons",
            scale=0.5,
            iterations=2,
            field_sigma=1.0,
            update_sigma=0.0,
            metric_radius=4,
            learning_rate=1.0,
        )

        self.assertEqual((16, 16, 2), field.shape)
        self.assertEqual(np.float32, field.dtype)
        self.assertTrue(np.isfinite(field).all())
        np.testing.assert_allclose(field, 0.0, atol=1.0e-6)
        self.assertTrue(np.isfinite(metric))


class DisplacementMapInputTests(unittest.TestCase):
    def test_frame_sequence_reuses_open_h5_dataset(self) -> None:
        with h5py.File("already_open.h5", "w", driver="core", backing_store=False) as hd:
            dataset = hd.create_dataset(
                "moment0",
                data=np.arange(24, dtype=np.float32).reshape(3, 2, 4),
            )
            with patch(
                "input_output.readers.frame_sequences.h5py.File",
                side_effect=AssertionError("HDF5 input was reopened"),
            ):
                sequence = FrameSequence(
                    Path("not-on-disk.h5"),
                    "moment0",
                    0,
                    10.0,
                    1.0,
                    99.5,
                    h5_source=dataset,
                )
                frames = list(sequence.iter_frames())

        self.assertEqual(3, sequence.frame_count)
        self.assertEqual(3, len(frames))
        self.assertEqual((2, 4, 3), frames[0].shape)

    def test_h5_replay_reads_each_source_frame_once(self) -> None:
        values = np.arange(5 * 3 * 4, dtype=np.float32).reshape(5, 3, 4)
        with tempfile.TemporaryDirectory() as tmp_dir:
            with h5py.File("replay.h5", "w", driver="core", backing_store=False) as hd:
                dataset = hd.create_dataset("moment0", data=values)
                sequence = FrameSequence(
                    Path("not-on-disk.h5"), "moment0", 0, 10.0, 1.0, 99.5,
                    h5_source=dataset, defer_h5_range=True,
                )
                with patch.object(
                    sequence, "_slice_h5_frame", wraps=sequence._slice_h5_frame
                ) as read_frame:
                    with sequence.cached_for_replay(3, Path(tmp_dir)) as replay:
                        mapping = replay.frames._mmap
                        first = list(replay.iter_frames())
                        second = list(replay.iter_frames())
                    self.assertIsNone(replay.frames)
                    self.assertTrue(mapping.closed)
                    self.assertEqual(5, read_frame.call_count)
                self.assertEqual(3, len(first))
                for left, right in zip(first, second):
                    np.testing.assert_array_equal(left, right)
                original = FrameSequence(
                    Path("not-on-disk.h5"), "moment0", 0, 10.0, 1.0, 99.5,
                    h5_source=dataset,
                )
                self.assertEqual(
                    (original.h5_value_min, original.h5_value_max),
                    (sequence.h5_value_min, sequence.h5_value_max),
                )
                for cached, direct in zip(first, original.iter_frames(3)):
                    np.testing.assert_array_equal(cached, direct)
            self.assertEqual([], list(Path(tmp_dir).iterdir()))

    def test_resolves_root_moment0_alias(self) -> None:
        with h5py.File("moment_alias.h5", "w", driver="core", backing_store=False) as hd:
            expected = hd.create_dataset("M0", data=np.ones((3, 2, 4), np.float32))

            resolved = HolodopplerSource(
                RawH5SourceReader(h5file=hd, label="HD"), {}
            ).moment("moment0")

            self.assertEqual(expected.name, resolved.name)

    def test_resolves_an_explicit_alternate_root_moment(self) -> None:
        with h5py.File("moment.h5", "w", driver="core", backing_store=False) as hd:
            expected = hd.create_dataset(
                "moment2",
                data=np.ones((3, 2, 4), np.float32),
            )

            resolved = HolodopplerSource(
                RawH5SourceReader(h5file=hd, label="HD"), {}
            ).moment("moment2")

            self.assertEqual(expected.name, resolved.name)

    def test_combined_mask_prefers_vessel_mask_and_aligns_transposed_axes(self) -> None:
        vessel = np.asarray(
            [[1, 0], [0, 1], [0, 0], [1, 0]],
            dtype=np.uint8,
        )
        with h5py.File("mask.h5", "w", driver="core", backing_store=False) as dv:
            dv.create_dataset(VESSEL_MASK_PATH, data=vessel)
            dv.create_dataset(LABELED_VESSELS_PATH, data=np.ones_like(vessel))

            mask, source = resolve_retina_mask(dv, (2, 4))

        self.assertEqual(VESSEL_MASK_PATH, source)
        np.testing.assert_array_equal(mask, vessel.T.astype(bool))

    def test_combined_mask_falls_back_to_labeled_vessels(self) -> None:
        labeled = np.asarray([[0, 3], [7, 0]], dtype=np.int32)
        with h5py.File("mask.h5", "w", driver="core", backing_store=False) as dv:
            dv.create_dataset(LABELED_VESSELS_PATH, data=labeled)

            mask, source = resolve_retina_mask(dv, labeled.shape)

        self.assertEqual(LABELED_VESSELS_PATH, source)
        np.testing.assert_array_equal(mask, labeled != 0)

    def test_combined_mask_falls_back_to_artery_vein_union(self) -> None:
        artery = np.asarray([[1, 0], [0, 0]], dtype=np.uint8)
        vein = np.asarray([[0, 0], [0, 1]], dtype=np.uint8)
        with h5py.File("mask.h5", "w", driver="core", backing_store=False) as dv:
            dv.create_dataset(ARTERY_MASK_PATH, data=artery)
            dv.create_dataset(VEIN_MASK_PATH, data=vein)

            mask, source = resolve_retina_mask(dv, artery.shape)

        self.assertEqual(f"{ARTERY_MASK_PATH}+{VEIN_MASK_PATH}", source)
        np.testing.assert_array_equal(mask, (artery | vein).astype(bool))

    def test_explicit_artery_vein_and_labeled_modes_use_requested_dataset(self) -> None:
        values = {
            ARTERY_MASK_PATH: np.asarray([[1, 0], [0, 0]], dtype=np.uint8),
            VEIN_MASK_PATH: np.asarray([[0, 1], [0, 0]], dtype=np.uint8),
            LABELED_VESSELS_PATH: np.asarray([[0, 0], [5, 0]], dtype=np.int32),
        }
        with h5py.File("mask.h5", "w", driver="core", backing_store=False) as dv:
            for path, value in values.items():
                dv.create_dataset(path, data=value)

            for mode, path in (
                ("artery", ARTERY_MASK_PATH),
                ("vein", VEIN_MASK_PATH),
                ("labeled", LABELED_VESSELS_PATH),
            ):
                with self.subTest(mode=mode):
                    mask, source = resolve_retina_mask(dv, (2, 2), mode)
                    self.assertEqual(path, source)
                    np.testing.assert_array_equal(mask, values[path] != 0)

    def test_both_mode_resolves_separate_artery_and_vein_masks(self) -> None:
        artery = np.asarray([[1, 0], [0, 0]], dtype=np.uint8)
        vein = np.asarray([[0, 0], [0, 1]], dtype=np.uint8)
        with h5py.File("mask.h5", "w", driver="core", backing_store=False) as dv:
            dv.create_dataset(ARTERY_MASK_PATH, data=artery)
            dv.create_dataset(VEIN_MASK_PATH, data=vein)

            masks = resolve_retina_masks(dv, artery.shape, "both")

        self.assertEqual("both", DisplacementMapPipelineConfig().mask_mode)
        self.assertEqual(["artery", "vein"], [item.name for item in masks])
        np.testing.assert_array_equal(masks[0].mask, artery != 0)
        np.testing.assert_array_equal(masks[1].mask, vein != 0)


class DisplacementMapRunnerTests(unittest.TestCase):
    def test_prepares_both_fields_without_writing_dense_field_to_h5(self) -> None:
        self._check_field_publication(False)

    def test_video_failure_preserves_both_accepted_fields(self) -> None:
        self._check_field_publication(True)

    def test_one_failed_vessel_keeps_the_other_field_and_video(self) -> None:
        self._check_field_publication(False, fail_vessel=True)

    def _check_field_publication(self, fail_video, fail_vessel=False):
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            hd_path = root / "scan_HD.h5"
            dv_path = root / "scan_DV.h5"
            output_h5_path = root / "work.h5"
            moment = np.ones((3, 2, 4), dtype=np.float32)
            artery = np.asarray(
                [[1, 0, 1, 0], [0, 1, 0, 1]],
                dtype=np.uint8,
            )
            vein = np.asarray(
                [[0, 1, 0, 1], [1, 0, 1, 0]],
                dtype=np.uint8,
            )
            with h5py.File(hd_path, "w") as hd:
                hd.create_dataset("moment0", data=moment)
                hd.create_dataset(
                    "HD_parameters",
                    data=json.dumps({"sampling_freq": 100.0, "batch_stride": 10.0}),
                )
            with h5py.File(dv_path, "w") as dv:
                dv.create_dataset(ARTERY_MASK_PATH, data=artery)
                dv.create_dataset(VEIN_MASK_PATH, data=vein)

            manager = OutputManager(
                HoloRunLayout.from_holo(
                    root / "scan.holo",
                    output_root=root / "outputs",
                )
            )

            replay_ids = []

            def fake_motion_map(
                config,
                *,
                analysis_mask_array,
                magnitude_video_path,
                h5_source,
                frame_replay,
                log_label,
                raw_reference,
                render_video,
                registration_workers,
                native_threads,
            ):
                self.assertEqual("moment0", config.h5_dataset)
                self.assertEqual(10.0, config.h5_fps)
                self.assertEqual("/moment0", h5_source.name)
                self.assertIn(config.output_dir.name, log_label)
                replay_ids.append(id(frame_replay))
                self.assertFalse(render_video)
                self.assertEqual(3, raw_reference[1])
                self.assertFalse(raw_reference[0].flags.writeable)
                if np.array_equal(analysis_mask_array, artery.astype(bool)):
                    if fail_vessel:
                        raise RuntimeError("synthetic registration failure")
                    field_value = 1.0
                elif np.array_equal(analysis_mask_array, vein.astype(bool)):
                    field_value = 2.0
                else:
                    self.fail("Unexpected displacement analysis mask.")
                field_path = config.output_dir / "displacement_field.npy"
                np.save(
                    field_path,
                    np.full((3, 2, 4, 2), field_value, dtype=np.float32),
                )
                return {"displacement_field": field_path}

            def encode(config, *, magnitude_video_path, log_label):
                self.assertIn("registered_fields", accepted)
                self.assertFalse(magnitude_video_path.exists())
                if fail_video and config.output_dir.name == "artery":
                    raise RuntimeError("synthetic encoding failure")
                magnitude_video_path.write_bytes(b"fake avi")

            with (
                h5py.File(hd_path, "r") as hd,
                h5py.File(dv_path, "r") as dv,
                ProductStorage() as product_storage,
                patch(
                    "pipelines.displacement_map.runner.create_retinal_motion_map",
                    side_effect=fake_motion_map,
                ),
                patch("pipelines.displacement_map.runner.render_retinal_motion_map_video", side_effect=encode),
                patch("pipelines.displacement_map.runner.compute_mean_reference",
                      wraps=compute_mean_reference) as mean,
            ):
                output_h5 = OutputModel(product_storage, output_h5_path)
                accepted = {}
                pipeline_name = "displacement_map"
                invocation = PipelineInvocation(
                    environment=InvocationEnvironment(
                        inputs=PipelineInputs(
                            hd=PipelineInputSource(RawH5SourceReader(h5file=hd, label="HD"), {}),
                            dv=PipelineInputSource(RawH5SourceReader(h5file=dv, label="DV"), {}),
                        ),
                        settings=InvocationSettings(
                            configs={}, pipeline_options={}, pipeline_order=(pipeline_name,),
                            pipeline_targets=(pipeline_name,),
                            run_settings=UserSettings(values={"band_ratio_frequency_scale_hz": 1}),
                        ),
                        work_h5=output_h5,
                    ),
                    output_manager=manager,
                    variables={},
                    on_product_commit=lambda stage, name, handle: accepted.update({name: handle}),
                )
                expected = self.assertRaisesRegex(RuntimeError, "synthetic encoding failure") if fail_video else nullcontext()
                with expected:
                    outcome = _run_pipeline_descriptor(
                        PipelineDescriptor(
                            pipeline_name, pipeline_name, True,
                            pipeline_factory=lambda: SimpleNamespace(
                                name=pipeline_name, run=run_displacement_map,
                            ),
                        ),
                        invocation,
                    )
                if not fail_video:
                    self.assertEqual("partial" if fail_vessel else "succeeded", outcome.status)
                mean.assert_called_once()
                self.assertEqual(1, len(set(replay_ids)))
                self.assertNotIn("ProcessingMoments/DisplacementMap", output_h5)
                self.assertNotIn("Processing/Displacement", output_h5)
                self.assertNotIn("ProcessingWidth/Displacement", output_h5)
                registration_product = DataManager(product_storage).read(accepted["registered_fields"])
                self.assertEqual(registration_product["registration_method"], DisplacementMapPipelineConfig().registration_method)
                if fail_vessel:
                    self.assertNotIn("artery", registration_product["fields"])
                else:
                    np.testing.assert_array_equal(registration_product["fields"]["artery"], 1.0)
                np.testing.assert_array_equal(registration_product["fields"]["vein"], 2.0)

            for vessel in ("artery", "vein"):
                video_path = manager.path_for(
                    OutputType.AVI,
                    f"displacement_maps/{vessel}_{MAGNITUDE_VIDEO_FILENAME}",
                )
                self.assertEqual(
                    manager.layout.ef_dir / "avi" / "displacement_maps",
                    video_path.parent,
                )
                if (fail_video or fail_vessel) and vessel == "artery":
                    self.assertFalse(video_path.exists())
                else:
                    self.assertEqual(b"fake avi", video_path.read_bytes())


@pytest.mark.parametrize("initialization", ["zero", "previous"])
def test_parallel_fields_preserve_temporal_median_ema_and_previous_initialization(tmp_path, initialization):
    from threading import Lock
    from time import sleep
    from dataclasses import replace
    from pipelines.displacement_map import calculator
    from pipelines.displacement_map.parameters import MotionMapConfig
    from runtime_limits import use_thread_allowance

    y, x = np.mgrid[:32, :32]
    image = np.exp(-((x - 16) ** 2 + (y - 16) ** 2) / 25).astype(np.float32)
    frames = np.stack([np.roll(image, shift, axis=1) for shift in (0, 1, -1, 2, 0, -2, 1)])
    path = tmp_path / "moments.h5"
    active = peak = 0
    lock = Lock()
    real_estimate = registration.estimate_registration_field

    def estimate(**kwargs):
        nonlocal active, peak
        with lock:
            active += 1
            peak = max(peak, active)
        try:
            sleep(0.005)  # Force overlapping real registrations, without changing their values.
            return real_estimate(**kwargs)
        finally:
            with lock:
                active -= 1

    config = MotionMapConfig(
        path,
        tmp_path / "sequential",
        iterations=3,
        registration_initialization=initialization,
        temporal_median_window=3,
        temporal_alpha=0.4,
    )
    with h5py.File(path, "w") as hd, use_thread_allowance(4):
        source = hd.create_dataset("moment0", data=frames)
        first = calculator.create_retinal_motion_map(
            config, h5_source=source, render_video=False, native_threads=1
        )
        with patch.object(calculator, "estimate_registration_field", side_effect=estimate):
            second = calculator.create_retinal_motion_map(
                replace(config, output_dir=tmp_path / "parallel"),
                h5_source=source,
                render_video=False,
                registration_workers=4,
                native_threads=1,
            )
    assert peak == (4 if initialization == "zero" else 1)
    np.testing.assert_array_equal(
        np.load(first["displacement_field"]), np.load(second["displacement_field"])
    )


def test_magnitude_avi_renders_masked_frames(tmp_path: Path, capsys) -> None:
    magnitudes = np.zeros((2, 16, 16), dtype=np.float32)
    magnitudes[:, :, 8:] = 2.0
    mask = np.ones((16, 16), dtype=bool)
    mask[:8, :] = False
    target = tmp_path / "displacement_magnitude.avi"
    progress = []

    display_range = write_magnitude_avi(
        target,
        magnitudes,
        frame_count=2,
        valid_mask=mask,
        fps=25.0,
        normalization="global-minmax",
        low_percentile=1.0,
        high_percentile=99.5,
        fixed_maximum=3.0,
        gamma=1.0,
        visualization_sigma=0.0,
        on_progress=lambda completed, total: progress.append((completed, total)),
    )

    assert display_range == (0.0, 2.0)
    assert progress == [(1, 2), (2, 2)]
    assert capsys.readouterr() == ("", "")
    contents = target.read_bytes()
    assert contents[:4] == b"RIFF"
    assert contents[8:12] == b"AVI "
    assert b"MJPG" in contents
    assert b"idx1" in contents
    first_frame = contents.index(b"00dc", contents.index(b"movi") + 4)
    frame_size = struct.unpack_from("<I", contents, first_frame + 4)[0]
    with Image.open(BytesIO(contents[first_frame + 8 : first_frame + 8 + frame_size])) as image:
        decoded = np.asarray(image.convert("RGB"))
    assert np.max(decoded[2, 12]) < 10  # Masked high-magnitude pixel.
    assert np.max(decoded[12, 2]) < 10
    assert np.min(decoded[12, 12]) > 245


@pytest.mark.parametrize("fail_in_consumer", [False, True])
def test_video_replay_releases_cache_with_retained_frames(tmp_path, fail_in_consumer):
    # Supply decoded video frames without depending on a platform video codec.
    sequence = FrameSequence.__new__(FrameSequence)
    sequence.is_h5 = False
    sequence.frame_count, sequence.height, sequence.width = 3, 2, 4
    values = np.arange(72, dtype=np.uint8).reshape(3, 2, 4, 3)
    retained = None
    iterator = None
    with patch.object(sequence, "iter_frames", return_value=iter(values)):
        try:
            with sequence.cached_for_replay(None, tmp_path) as replay:
                mapping = replay.frames._mmap
                iterator = replay.iter_frames()
                retained = next(iterator)
                assert type(retained) is np.ndarray
                assert not np.shares_memory(retained, replay.frames)
                retained[:] = 0
                np.testing.assert_array_equal(next(replay.iter_frames()), values[0])
                if fail_in_consumer:
                    raise ValueError("consumer failed")
        except ValueError as error:
            assert fail_in_consumer
            assert str(error) == "consumer failed"
    assert replay.frames is None
    assert mapping.closed
    assert list(tmp_path.iterdir()) == []
    np.testing.assert_array_equal(retained, np.zeros_like(values[0]))
    with pytest.raises(RuntimeError, match="cache is closed"):
        next(iterator)


@pytest.mark.parametrize("source_kind", ["video", "h5"])
def test_replay_closes_cache_when_source_read_fails(tmp_path, source_kind):
    sequence = FrameSequence.__new__(FrameSequence)
    sequence.is_h5 = source_kind == "h5"
    sequence.frame_count, sequence.height, sequence.width = 3, 2, 4
    failure = ValueError("source read failed")
    mappings = []
    open_memmap = np.lib.format.open_memmap

    def track_mapping(*args, **kwargs):
        frames = open_memmap(*args, **kwargs)
        mappings.append(frames._mmap)
        return frames

    def video_frames(_limit):
        yield np.zeros((2, 4, 3), dtype=np.uint8)
        raise failure

    with h5py.File("failed_replay.h5", "w", driver="core", backing_store=False) as hd:
        sequence.h5_source = hd.create_dataset("moment0", shape=(3, 2, 4), dtype=np.float32)
        sequence.h5_frame_axis = 0
        with (
            patch(
                "input_output.readers.frame_sequences.np.lib.format.open_memmap",
                side_effect=track_mapping,
            ),
            patch.object(sequence, "iter_frames", side_effect=video_frames),
            patch.object(
                sequence, "_slice_h5_frame",
                side_effect=[np.zeros((2, 4), np.float32), failure],
            ),
        ):
            with pytest.raises(ValueError, match="source read failed") as caught:
                with sequence.cached_for_replay(None, tmp_path):
                    pytest.fail("A partially filled cache must not be replayed")
            assert caught.value is failure
            # Keep the exception and its traceback alive while checking cleanup.
            assert len(mappings) == 1
            assert mappings[0].closed
            assert list(tmp_path.iterdir()) == []


if __name__ == "__main__":
    unittest.main()
