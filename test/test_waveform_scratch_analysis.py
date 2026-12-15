from __future__ import annotations

import unittest
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest

from input_output.schema import EyeFlowOutputPaths, ImageMaps
from pipeline_engine.data.scratch import RunArrayStorage
from pipelines.velocity.estimation import (
    _reconstruct_background,
    _signed_rms_difference,
    _telea_inpaint_frames,
    estimate_retinal_velocity,
)
from pipelines.velocity.models import (
    RetinalVelocity,
    RetinalVelocityMaps,
    VesselVelocity,
    VesselVelocitySignals,
)
from pipelines.velocity.outputs import (
    pack_velocity_outputs,
)
from pipelines.velocity_analysis.outputs.continuous import pack_continuous_velocity_outputs


class ChunkedAnalysisAndSchemaTests(unittest.TestCase):
    def test_signed_rms_difference_avoids_float32_square_overflow(self) -> None:
        foreground = np.asarray([3.0e20], dtype=np.float32)
        background = np.asarray([1.0e20], dtype=np.float32)

        with np.errstate(over="raise"):
            actual = _signed_rms_difference(foreground, background)

        self.assertTrue(np.all(np.isfinite(actual)))
        np.testing.assert_allclose(
            actual,
            np.sqrt(8.0) * np.float32(1.0e20),
            rtol=1e-6,
        )

    def test_batched_inpainting_matches_independent_frames(self) -> None:
        import cv2

        rng = np.random.default_rng(8)
        frames = rng.random((8, 256, 256), dtype=np.float32)
        mask = np.zeros((256, 256), dtype=bool)
        mask[80:160, 100:180] = True

        expected = np.stack(
            [cv2.inpaint(frame, mask.astype(np.uint8), 5, cv2.INPAINT_TELEA) for frame in frames],
            axis=0,
        )
        with patch("pipelines.velocity.estimation.cpu_count", return_value=4), patch(
            "pipelines.velocity.estimation.cap_parallel_jobs", return_value=4,
        ):
            actual = _telea_inpaint_frames(frames, mask)

        np.testing.assert_allclose(actual, expected, rtol=1e-6, atol=1e-6)

    def test_reconstruction_flags_and_repairs_outliers_using_each_frames_background(self):
        frames = np.array([
            [[800, 800, 100], [100, 120, 120]],
            [[800, 800, 10], [10, 20, 20]],
            [[800, 800, 200], [200, 400, 400]],
            [[800, 800, 2], [3, 4, np.nan]],
        ], dtype=np.float32)
        mask = np.array([[True, True, False], [False, False, False]])
        inpainted = frames.copy()
        inpainted[:, 0, :2] = [[124, 96], [80, 20.5], [np.nan, -500], [np.inf, 4.1]]
        with patch("cv2.inpaint", side_effect=list(inpainted)):
            actual = _reconstruct_background(frames, mask)

        expected = frames.copy()
        expected[:, 0, :2] = [[124, 96], [20, 20.5], [300, 200], [3, 4.1]]
        expected[3, 1, 2] = 3
        np.testing.assert_array_equal(actual.frequency_hz, expected)
        np.testing.assert_array_equal(actual.repaired_frames, [False, True, True, True])

    def test_velocity_estimator_uses_summary_only_frequency_intermediates(
        self,
    ) -> None:
        rng = np.random.default_rng(9)
        moment0 = (1.0 + rng.random((3, 16, 16))).astype(np.float32)
        moment2 = (2.0 + rng.random((3, 16, 16))).astype(np.float32)
        artery = np.zeros((16, 16), dtype=bool)
        vein = np.zeros_like(artery)
        artery[6, 6] = True
        vein[9, 9] = True
        optic_disc_center = (8.0, 8.0)

        result = estimate_retinal_velocity(
            image_maps=ImageMaps(moment0=moment0, moment2=moment2),
            artery_mask=artery,
            vein_mask=vein,
            optic_disc_center=optic_disc_center,
            local_background_dist=1,
            retain_velocity_video=False,
        )
        self.assertIsNone(result.maps.velocity)
        self.assertEqual((16, 16), result.maps.delta_frms_average.shape)
        self.assertEqual((3,), result.artery.frms.shape)

        retained = estimate_retinal_velocity(
            image_maps=ImageMaps(moment0=moment0, moment2=moment2),
            artery_mask=artery,
            vein_mask=vein,
            optic_disc_center=optic_disc_center,
            local_background_dist=1,
            retain_velocity_video=True,
        )
        self.assertIsInstance(retained.maps.velocity, np.ndarray)
        self.assertEqual(moment0.shape, retained.maps.velocity.shape)
        self.assertEqual(np.dtype(np.float32), retained.maps.velocity.dtype)

        with TemporaryDirectory() as directory:
            with RunArrayStorage(Path(directory), memory_budget_bytes=moment0.nbytes) as storage:
                first_video = storage.empty_float32(moment0.shape)
                self.assertNotIsInstance(first_video, np.memmap)
                backed = estimate_retinal_velocity(
                    image_maps=ImageMaps(moment0=moment0, moment2=moment2),
                    artery_mask=artery,
                    vein_mask=vein,
                    optic_disc_center=optic_disc_center,
                    local_background_dist=1,
                    velocity_video_allocator=storage.empty_float32,
                )
                self.assertIsInstance(backed.maps.velocity, np.memmap)
                np.testing.assert_array_equal(backed.maps.velocity, retained.maps.velocity)
                scratch_directory = storage.scratch_directory
                self.assertTrue(scratch_directory.is_dir())
                self.assertNotEqual(Path(directory), scratch_directory.parent)
            self.assertFalse(scratch_directory.exists())
            with patch(
                "pipeline_engine.data.scratch.shutil.disk_usage",
                return_value=SimpleNamespace(free=0),
            ):
                with RunArrayStorage(Path(directory), memory_budget_bytes=0) as storage:
                    with self.assertRaisesRegex(OSError, "Insufficient local scratch"):
                        storage.empty_float32(moment0.shape)

    def test_disabled_vein_keeps_artery_background_and_returns_nan_signals(
        self,
    ) -> None:
        rng = np.random.default_rng(19)
        moment0 = (1.0 + rng.random((3, 16, 16))).astype(np.float32)
        moment2 = (2.0 + rng.random((3, 16, 16))).astype(np.float32)
        artery = np.zeros((16, 16), dtype=bool)
        source_vein = np.zeros_like(artery)
        artery[6, 6] = True
        source_vein[9, 9] = True
        background = artery | source_vein

        expected = estimate_retinal_velocity(
            image_maps=ImageMaps(moment0=moment0, moment2=moment2),
            artery_mask=artery,
            vein_mask=source_vein,
            optic_disc_center=(8.0, 8.0),
            local_background_dist=1,
            retain_velocity_video=False,
        )
        actual = estimate_retinal_velocity(
            image_maps=ImageMaps(moment0=moment0, moment2=moment2),
            artery_mask=artery,
            vein_mask=np.zeros_like(source_vein),
            background_mask=background,
            optic_disc_center=(8.0, 8.0),
            local_background_dist=1,
            retain_velocity_video=False,
        )

        np.testing.assert_array_equal(
            actual.artery.velocity,
            expected.artery.velocity,
        )
        for values in (
            actual.vein.velocity,
            actual.vein.frms,
            actual.vein.frms_background,
            actual.vein.delta_frms,
        ):
            self.assertTrue(np.all(np.isnan(values)))

    def test_active_schema_has_no_published_velocity_video_or_analysis_group(self) -> None:
        schema = EyeFlowOutputPaths.active()
        self.assertEqual("eyeflow_v2", schema.name)
        self.assertEqual(
            "ProcessingMoments/Velocity/Continuous/Global/Filtered/ArterySignal",
            schema.analysis.retinal_artery_velocity_signal_filtered,
        )
        self.assertEqual(
            "ProcessingMoments/Velocity/Continuous/Global/Filtered/VeinSignal",
            schema.analysis.retinal_vein_velocity_signal_filtered,
        )
        self.assertEqual(
            "ProcessingMoments/Velocity/Continuous/Segments/Raw/ArterySignal",
            schema.artery_segments.velocity_signal,
        )
        self.assertEqual(
            "ProcessingMoments/Velocity/Continuous/Segments/Filtered/ArterySignal",
            schema.artery_segments.velocity_signal_filtered,
        )
        self.assertEqual(
            "ProcessingMoments/Velocity/Continuous/Segments/Raw/VeinSignal",
            schema.vein_segments.velocity_signal,
        )
        self.assertEqual(
            "ProcessingMoments/Velocity/Continuous/Segments/Filtered/VeinSignal",
            schema.vein_segments.velocity_signal_filtered,
        )
        self.assertEqual(
            "ProcessingMoments/Maps/VelocityAverageMasked/value",
            schema.analysis.velocity_map_avg_masked,
        )
        self.assertEqual(
            "ProcessingMoments/Maps/FRMSAverage/value",
            schema.analysis.fRMS_avg,
        )
        self.assertEqual(
            "ProcessingMoments/Maps/FRMSBackgroundAverage/value",
            schema.analysis.fRMS_bkg_avg,
        )
        self.assertTrue(
            schema.segmentation.artery.branch_label_map.startswith("ImageFeatures/")
        )
        typed = _typed_velocity()
        shared = pack_velocity_outputs(typed)
        velocity = pack_continuous_velocity_outputs(typed)
        metrics = {**shared, **velocity}

        self.assertFalse(any(path.startswith("analysis/") for path in metrics))
        self.assertFalse(
            any(value is typed.maps.velocity for value in metrics.values())
        )
        self.assertNotIn(schema.analysis.retinal_artery_velocity_signal, shared)
        self.assertNotIn(schema.analysis.retinal_vein_velocity_signal, shared)
        self.assertEqual(
            {
                schema.analysis.retinal_artery_velocity_signal,
                schema.analysis.retinal_vein_velocity_signal,
                schema.analysis.retinal_artery_velocity_signal_filtered,
                schema.analysis.retinal_vein_velocity_signal_filtered,
            },
            set(velocity),
        )

def _typed_velocity() -> RetinalVelocity:
    signal = np.arange(8, dtype=np.float32)
    zeros = np.zeros_like(signal)
    cardiac_cycle = SimpleNamespace(
        systole=SimpleNamespace(
            systole_indexes=np.asarray([1, 5], dtype=np.int32),
            min_peak_distance=1,
            min_peak_height=np.float32(0.0),
        ),
        spectral=SimpleNamespace(
            fundamental_hz=1.0,
            heart_rate_bpm=60.0,
            heart_rate_ste_bpm=0.0,
            period_seconds=1.0,
        ),
    )
    return RetinalVelocity(
        maps=RetinalVelocityMaps(
            velocity=np.ones((8, 4, 4), dtype=np.float32),
            moment0_average=np.ones((4, 4), dtype=np.float32),
            velocity_average_masked=np.zeros((4, 4), dtype=np.float32),
            frms_average=np.ones((4, 4), dtype=np.float32),
            frms_background_average=np.ones((4, 4), dtype=np.float32),
            delta_frms_average=np.ones((4, 4), dtype=np.float32),
            section_mask=np.ones((4, 4), dtype=bool),
        ),
        artery=VesselVelocity(
            signals=VesselVelocitySignals(signal, zeros, zeros, zeros),
            velocity_filtered=signal,
        ),
        vein=VesselVelocity(
            signals=VesselVelocitySignals(signal, zeros, zeros, zeros),
            velocity_filtered=signal,
        ),
        vessel_frms_background=zeros,
        cardiac_cycle=cardiac_cycle,
        cardiac_cycle_source="artery",
        dt_seconds=0.1,
    )


@pytest.mark.parametrize("method", ["doppler_moments", "frequency_bands"])
def test_velocity_estimator_is_independent_of_frame_chunk_size(monkeypatch, method):
    rng = np.random.default_rng(42)
    shape = (9, 14, 12)
    power = (0.5 + rng.random(shape)).astype(np.float32)
    ratio = (0.5 + 3.0 * rng.random(shape)).astype(np.float32)
    images = ImageMaps(moment0=power, moment2=1e10 * ratio**2, band_lf=power, band_hf=power * ratio)
    artery = np.zeros(shape[1:], dtype=bool)
    vein = np.zeros_like(artery)
    artery[4:7, 3:6] = True
    vein[8:11, 7:10] = True
    options = dict(
        image_maps=images,
        velocity_estimation_method=method,
        artery_mask=artery,
        vein_mask=vein,
        optic_disc_center=(5.5, 6.5),
        local_background_dist=1,
    )
    chunk_size = "pipelines.velocity.estimation.SCRATCH_FRAME_CHUNK_SIZE"
    monkeypatch.setattr(chunk_size, shape[0])
    whole = estimate_retinal_velocity(**options)
    monkeypatch.setattr(chunk_size, 4)
    chunked = estimate_retinal_velocity(**options)

    np.testing.assert_equal(asdict(chunked), asdict(whole))


if __name__ == "__main__":
    unittest.main()
