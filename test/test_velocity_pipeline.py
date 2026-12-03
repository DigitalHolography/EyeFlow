import json
import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import patch

import h5py
import numpy as np
import pytest

from app_settings import UserSettings
from calculations.blood_flow_velocity.signal_analysis.cardiac_cycle import (
    SuspectedMissedBeatGap,
)
from input_output.output_manager import OutputManager
from input_output.runs.layout import HoloRunLayout
from input_output.schema import EyeFlowOutputPaths
from input_output.schema.doppler_view import (
    DV_ARTERY_MASK_PATH, DV_CONFIG_FILENAME, DV_VEIN_MASK_PATH,
)
from input_output.schema.eyeflow_output import processing_path
from input_output.schema.holodoppler import HD_BAND_HF_PATH, HD_BAND_LF_PATH
from pipeline_engine.execution.runtime import run_pipelines_to_output
from pipelines import load_pipeline_catalog
from pipelines.velocity import estimation
from pipelines.velocity.models import (
    RetinalVelocityData,
    RetinalVelocityMaps,
    VesselVelocitySignals,
)
from pipelines.velocity.runner import _log_cardiac_cycle_warnings, detect_velocity_cardiac_cycles
from pipelines.velocity.signal_processing import build_velocity


class RetinalVelocityTests(unittest.TestCase):
    def test_detector_receives_unfiltered_signed_physical_velocity(self):
        data = replace(
            _retinal_velocity_data(np.ones((6, 3, 3), dtype=np.float32)),
            artery=_vessel_signals(np.arange(6, dtype=np.float32) - 2),
            vein=_vessel_signals(3 - np.arange(6, dtype=np.float32)),
        )
        with patch(
            "pipelines.velocity.runner.cardiac_cycles_from_available_vessel",
            return_value=(_cardiac_cycle(), "artery"),
        ) as detector:
            detect_velocity_cardiac_cycles(data, dt_seconds=0.02)
        artery, vein = detector.call_args.args
        self.assertIs(artery, data.artery.velocity)
        self.assertIs(vein, data.vein.velocity)
        self.assertEqual(detector.call_args.kwargs["dt_seconds"], 0.02)

    def test_continuous_velocity_filters_raw_signal_without_double_filtering(self):
        cycle = _cardiac_cycle()
        cycle.systole.signal_filtered = np.full(6, 999.0, dtype=np.float32)
        data = _retinal_velocity_data(np.ones((6, 3, 3), dtype=np.float32))
        with patch(
            "pipelines.velocity.signal_processing._filter",
            side_effect=lambda signal, *_: np.asarray(signal) + 10.0,
        ):
            result = build_velocity(data, cycle, "artery", dt_seconds=0.02)
        np.testing.assert_array_equal(result.continuous("artery"), np.arange(6) + 10.0)
        self.assertIs(result.cardiac_cycle, cycle)

    def test_missed_beat_gap_is_recorded_as_a_warning(self):
        gap = SuspectedMissedBeatGap(
            start_index=100,
            stop_index=180,
            interval_samples=80,
            estimated_period_samples=40.0,
            estimated_multiple=2,
        )
        analysis = SimpleNamespace(systole=SimpleNamespace(suspected_missed_beat_gaps=(gap,)))

        with patch("pipelines.velocity.runner.Logger.log_warning") as warning:
            _log_cardiac_cycle_warnings(
                analysis,
                "artery",
                dt_seconds=0.01,
            )

        warning.assert_called_once()
        message = warning.call_args.args[0]
        self.assertIn("frames 100 to 180", message)
        self.assertIn("2x the estimated cardiac period", message)
        self.assertIn("retained", message)


@pytest.mark.parametrize(("selection", "has_moments", "invalid_bands"), [
    ("both", True, False),
    ("bandratio", True, False),
    ("bandratio", False, False),
    ("both", True, True),
])
def test_band_ratio_uses_moments_beat_timing(
    tmp_path, inline_output_service, monkeypatch, selection, has_moments, invalid_bands,
):
    hd_path = tmp_path / "HD.h5"
    dv_root = tmp_path / "DV"
    dv_path = dv_root / "h5" / "DV.h5"
    dv_path.parent.mkdir(parents=True)
    config_dir = dv_root / "json"
    config_dir.mkdir()
    (config_dir / DV_CONFIG_FILENAME).write_text(
        json.dumps({"VelocityEstimation": {"LocalBackgroundDist": 7}}), encoding="utf-8",
    )
    frames = np.arange(360)
    volume = np.ones((frames.size, 16, 16), dtype=np.float32)
    artery = np.zeros(volume.shape[1:], dtype=bool)
    artery[6:11, 8:13] = True
    centers = np.arange(45, 340, 70)
    pulse = np.exp(-0.5 * ((frames[:, None] - centers) / 5) ** 2).sum(axis=1)
    band_high = 2 * volume
    band_high[:, 8, 10] = 3 + np.roll(pulse, 15)
    band_high[[48, 113], 0, 0] = 2.5
    if invalid_bands:
        band_high[0, 0, 0] = np.nan

    telea_inpaint = estimation._telea_inpaint_at_working_scale

    def inpaint_with_outlier(source, mask, measured_peak, working_peak):
        result = telea_inpaint(source, mask, measured_peak, working_peak)
        result[source[:, 0, 0] == 2.5, 8, 10] = 2000.0
        return result

    monkeypatch.setattr(estimation, "_telea_inpaint_at_working_scale", inpaint_with_outlier)
    debug_messages = []
    monkeypatch.setattr(estimation.Logger, "log_debug", debug_messages.append)
    with h5py.File(hd_path, "w") as hd:
        hd["HD_parameters"] = json.dumps({
            "sampling_freq": 100, "batch_stride": 1, "pixel_pitch": [20e-6, 20e-6],
        })
        if has_moments:
            moment_frequency = 2000 * volume
            moment_frequency[:, artery] = (2200 + 500 * pulse)[:, None]
            hd["moment0"] = volume
            hd["moment2"] = moment_frequency**2
        hd[HD_BAND_LF_PATH] = volume
        hd[HD_BAND_HF_PATH] = band_high
    with h5py.File(dv_path, "w") as dv:
        dv[DV_ARTERY_MASK_PATH] = artery
        dv[DV_VEIN_MASK_PATH] = np.zeros_like(artery)

    pipelines, _ = load_pipeline_catalog()
    descriptor = next(pipeline for pipeline in pipelines if pipeline.name == "velocity")
    output_path = run_pipelines_to_output(
        output_manager=OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo")),
        pipelines=[descriptor],
        holodoppler_h5=hd_path,
        dopplerview_h5=dv_path,
        settings=UserSettings(values={"velocity_estimation_method": selection}),
    )
    schema = EyeFlowOutputPaths.active()
    index_path = schema.cardiac_cycle.systolic_peak_frame_indices
    duration_path = schema.cardiac_cycle.systolic_cycle_duration_seconds
    with h5py.File(output_path) as output:
        if invalid_bands:
            failures = json.loads(output.attrs["execution_variant_failures"])
            assert "non-finite values" in failures["frequency_bands"]
            assert "ProcessingBandRatio" not in output
            np.testing.assert_allclose(output[index_path][()], centers - 5, rtol=0, atol=1)
            return

        boundaries = output[processing_path(index_path, "ProcessingBandRatio")]
        durations = output[processing_path(duration_path, "ProcessingBandRatio")]
        assert output["ProcessingBandRatio"].attrs["velocity_background_mask_operation"] == "erosion"
        assert output["ProcessingBandRatio"].attrs["velocity_background_mask_radius_px"] == 2
        assert output["ProcessingBandRatio"].attrs["velocity_inpainting_working_peak"] == 1000.0
        assert "ProcessingBandRatio/Velocity/QC/BackgroundRepairedFrames/value" not in output
        repair_messages = [
            msg for msg in debug_messages if "repaired background reconstruction" in msg
        ]
        assert repair_messages == [
            "frequency_bands: repaired background reconstruction in 2/360 frames "
            "(zero-based indices 48, 113)."
        ]
        assert boundaries.attrs["cardiac_cycle_detection_method"] == "doppler_moments"
        expected_source = "artery" if has_moments else "none"
        assert boundaries.attrs["cardiac_cycle_detection_source"] == expected_source
        if has_moments:
            np.testing.assert_allclose(boundaries[()], centers - 5, rtol=0, atol=1)
        else:
            np.testing.assert_array_equal(boundaries[()], [0, frames.size - 1])
        np.testing.assert_allclose(durations[()], np.diff(boundaries[()]) / 100)
        if selection == "both":
            moments_attrs = output["ProcessingMoments"].attrs
            assert moments_attrs["velocity_background_mask_operation"] == "dilation"
            assert moments_attrs["velocity_background_mask_radius_px"] == 2
            assert "velocity_inpainting_working_peak" not in moments_attrs
            np.testing.assert_array_equal(boundaries[()], output[index_path][()])
            np.testing.assert_array_equal(durations[()], output[duration_path][()])
        else:
            assert "ProcessingMoments" not in output


def _cardiac_cycle():
    spectral = SimpleNamespace(
        fundamental_hz=1.0,
        heart_rate_bpm=60.0,
        heart_rate_ste_bpm=0.0,
        period_seconds=1.0,
    )
    systole = SimpleNamespace(
        systole_indexes=np.asarray([0, 3, 5], dtype=np.int32),
        signal_filtered=np.arange(6, dtype=np.float32),
        min_peak_distance=2,
        min_peak_height=np.float32(1.0),
    )
    return SimpleNamespace(systole=systole, spectral=spectral)


def _retinal_velocity_data(velocity_map):
    signal = np.arange(velocity_map.shape[0], dtype=np.float32)
    return RetinalVelocityData(
        maps=_maps(velocity_map, shape=(3, 3)),
        artery=_vessel_signals(signal),
        vein=_vessel_signals(signal),
        vessel_frms_background=signal,
    )


def _maps(velocity, *, shape: tuple[int, int]) -> RetinalVelocityMaps:
    image = np.ones(shape, dtype=np.float32)
    return RetinalVelocityMaps(
        velocity=velocity,
        moment0_average=image,
        velocity_average_masked=image,
        frms_average=image,
        frms_background_average=image,
        delta_frms_average=image,
        section_mask=image.astype(bool),
    )


def _vessel_signals(velocity: np.ndarray) -> VesselVelocitySignals:
    values = np.ones(velocity.size, dtype=np.float32)
    return VesselVelocitySignals(
        velocity=velocity,
        frms=values,
        frms_background=values,
        delta_frms=values,
    )


if __name__ == "__main__":
    unittest.main()
