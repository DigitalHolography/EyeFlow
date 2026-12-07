import json
import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import patch

import h5py
import numpy as np
import pytest
from scipy import ndimage as ndi

from app_settings import UserSettings
from calculations.blood_flow_velocity.signal_analysis.cardiac_cycle import (
    SuspectedMissedBeatGap,
)
from calculations.blood_flow_velocity.signal_analysis.per_beat.segments import per_beat_segment_analysis
from calculations.blood_flow_velocity.signal_analysis.per_beat.signal import per_beat_signal_analysis
from calculations.topology import annulus_mask
from input_output.output_manager import OutputManager
from input_output.runs.layout import HoloRunLayout
from input_output.schema import EyeFlowOutputPaths
from input_output.schema.doppler_view import (
    DV_ARTERY_MASK_PATH, DV_CONFIG_FILENAME, DV_VEIN_MASK_PATH,
)
from input_output.schema.eyeflow_output import (
    band_ratio_simple_velocity_path, band_ratio_simple_waveform_paths, processing_path,
)
from input_output.schema.holodoppler import HD_BAND_HF_PATH, HD_BAND_LF_PATH
from input_output.schema.provenance import read_dataset_attrs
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
from pipelines.velocity_analysis import runner as velocity_analysis_runner
from pipelines.velocity_analysis.analysis.filtering import lowpass_velocity_signals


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


@pytest.mark.parametrize(("selection", "has_moments", "has_bands", "invalid_bands"), [
    ("both", True, True, False),
    ("bandratio", True, True, False),
    ("bandratio", False, True, False),
    ("both", True, True, True),
    ("doppler_moments", True, True, False),
    ("doppler_moments", True, False, False),
])
def test_velocity_workflows_share_background_outputs_and_moments_beat_timing(
    tmp_path, inline_output_service, monkeypatch, selection, has_moments, has_bands, invalid_bands,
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
    vein = np.zeros_like(artery)
    vein[3:5, 3:6] = True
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
        if has_bands:
            hd[HD_BAND_LF_PATH] = volume
            hd[HD_BAND_HF_PATH] = band_high
    with h5py.File(dv_path, "w") as dv:
        dv[DV_ARTERY_MASK_PATH] = artery
        dv[DV_VEIN_MASK_PATH] = vein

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
    background_products = (
        ("Inner_bkg", has_bands and not invalid_bands, 2, "frequency_bands", "ProcessingBandRatio", 2.0),
        ("Outer_bkg", has_moments, 2, "doppler_moments", "ProcessingMoments", 2000.0),
    )
    with h5py.File(output_path) as output:
        for vessel, vessel_mask in (("Artery", artery), ("Vein", vein)):
            inner_keys = [key for key in output[f"/Segmentation/{vessel}"] if key.startswith("Inner_bkg")]
            assert inner_keys == (["Inner_bkg"] if has_bands and not invalid_bands else [])
            for name, available, radius, method, root, frequency in background_products:
                path = f"/Segmentation/{vessel}/{name}"
                if not available:
                    assert path not in output
                    continue
                dataset = output[path]
                data = dataset[()]
                if method == "frequency_bands":
                    footprint = ndi.distance_transform_edt(vessel_mask) > radius
                else:
                    footprint = ndi.distance_transform_edt(~vessel_mask) <= radius
                footprint = footprint[::-1].T
                np.testing.assert_array_equal(np.isfinite(data), footprint)
                assert np.all(np.isnan(data[~footprint]))
                assert dataset.dtype == np.float32
                assert dataset.compression == "gzip"
                assert dataset.shuffle
                assert np.isnan(dataset.fillvalue)
                assert dataset.attrs["unit"] == "Hz"
                assert dataset.attrs["velocity_estimation_method"] == method
                assert list(dataset.attrs["dimDesc"]) == ["x", "y"]
                workflow_map = processing_path(schema.analysis.fRMS_bkg_avg, root)
                if workflow_map in output:
                    np.testing.assert_array_equal(data[footprint], output[workflow_map][()][footprint])
                else:
                    np.testing.assert_allclose(data[footprint], frequency, rtol=0.05)

        if selection == "doppler_moments":
            assert "ProcessingBandRatio" not in output
            np.testing.assert_allclose(output[index_path][()], centers - 5, rtol=0, atol=1)
            return
        if invalid_bands:
            failures = json.loads(output.attrs["execution_variant_failures"])
            assert "non-finite values" in failures["frequency_bands"]
            assert "ProcessingBandRatio" not in output
            np.testing.assert_allclose(output[index_path][()], centers - 5, rtol=0, atol=1)
            return

        boundaries = output[processing_path(index_path, "ProcessingBandRatio")]
        durations = output[processing_path(duration_path, "ProcessingBandRatio")]
        band_attrs = output["ProcessingBandRatio"].attrs
        assert band_attrs["velocity_background_mask_operation"] == "erosion"
        assert band_attrs["velocity_background_mask_radius_px"] == 2
        assert "velocity_background_mask_dilation_radius_px" not in band_attrs
        assert band_attrs["velocity_inpainting_working_peak"] == 1000.0
        velocity_path = schema.analysis.velocity_map_avg_masked
        assert "ProcessingBandRatio/Maps/VelocityAverageMasked_frms" not in output
        signed = output[processing_path(velocity_path, "ProcessingBandRatio")]
        assert signed.attrs["velocity_background_removal"] == "signed_rms_difference"
        simple = output[band_ratio_simple_velocity_path(velocity_path)]
        measured, background = (
            output[processing_path(path, "ProcessingBandRatio")][()]
            for path in (schema.analysis.fRMS_avg, schema.analysis.fRMS_bkg_avg)
        )
        np.testing.assert_allclose(
            simple[()], estimation._doppler_frequency_to_velocity_mm_s(measured - background), atol=1e-8,
        )
        assert simple.attrs["velocity_background_removal"] == "linear_subtraction"
        assert read_dataset_attrs(boundaries)["velocity_background_mask_radius_px"] == 2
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


@pytest.mark.parametrize("with_segments", (True, False))
def test_band_ratio_velocity_corrections_share_inpainting_and_beat_boundaries(
    tmp_path, real_output_service, monkeypatch, with_segments,
):
    hd_path = tmp_path / "HD.h5"
    dv_path = tmp_path / "DV.h5"
    vessel = np.zeros((64, 64), dtype=bool)
    vessel[29:36, 34:58] = True
    vein = np.zeros_like(vessel)
    vein[29:36, 6:27] = True
    disc = np.zeros_like(vessel)
    disc[28:37, 27:34] = True
    low = np.ones((16, *vessel.shape), dtype=np.float32)
    high = 2 * low
    high[:8, vessel] = 5
    high[8:, vessel] = 1
    high[:8, vein] = 4
    high[8:, vein] = 0.5
    with h5py.File(hd_path, "w") as hd:
        hd["HD_parameters"] = json.dumps({
            "sampling_freq": 100, "batch_stride": 1, "pixel_pitch": [20e-6, 20e-6],
        })
        hd[HD_BAND_LF_PATH] = low
        hd[HD_BAND_HF_PATH] = high
    with h5py.File(dv_path, "w") as dv:
        dv[DV_ARTERY_MASK_PATH] = vessel
        dv[DV_VEIN_MASK_PATH] = vein
        dv["segmentation/OpticDisc/mask"] = disc

    # A constant known fill isolates the correction and sampling from OpenCV's numerical drift.
    frames_inpainted = []

    def inpaint(source, mask, measured_peak, working_peak):
        frames_inpainted.append(source.shape[0])
        return np.where(mask, np.float32(2), source)

    monkeypatch.setattr(estimation, "_telea_inpaint_at_working_scale", inpaint)
    monkeypatch.setattr(velocity_analysis_runner, "_export_pulse_pngs", lambda *args: None)
    catalog, _ = load_pipeline_catalog()
    names = {"velocity", "topology_core", "velocity_analysis", "waveform_shape_metrics", "absolute_waveform_metrics"}
    if with_segments:
        names.add("lowrank_waveform_decomposition")
    descriptors = [entry for entry in catalog if entry.name in names]
    segment_options = ("segments", "quadrants") if with_segments else ()
    path = run_pipelines_to_output(
        output_manager=OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo")),
        pipelines=descriptors,
        pipeline_options={
            "velocity_analysis": ("segments",) if with_segments else (),
            "waveform_shape_metrics": segment_options,
            "absolute_waveform_metrics": segment_options,
            "lowrank_waveform_decomposition": ("quadrants",) if with_segments else (),
        },
        holodoppler_h5=hd_path,
        dopplerview_h5=dv_path,
        settings=UserSettings(values={"velocity_estimation_method": "bandratio", "band_limited_harmonics": 3}),
    )
    assert sum(frames_inpainted) == low.shape[0]
    schema = EyeFlowOutputPaths.active()
    comparison = band_ratio_simple_waveform_paths(schema)
    section = annulus_mask(
        vessel.shape, (30, 32), estimation.SECTION_INNER_RADIUS_FRAC, estimation.SECTION_OUTER_RADIUS_FRAC,
    )
    with h5py.File(path) as output:
        boundaries = output[processing_path(
            schema.cardiac_cycle.systolic_peak_frame_indices, "ProcessingBandRatio",
        )][:]
        for vessel_name, mask, offsets in (("artery", vessel, (3, -1)), ("vein", vein, (2, -1.5))):
            continuous = getattr(schema.analysis, f"retinal_{vessel_name}_velocity_signal")
            filtered_continuous = getattr(schema.analysis, f"retinal_{vessel_name}_velocity_signal_filtered")
            per_beat = getattr(schema, f"{vessel_name}_per_beat").velocity_signal
            filtered_paths = getattr(comparison, f"{vessel_name}_per_beat_filtered")
            continuous_path = processing_path(continuous, "ProcessingBandRatio")
            per_beat_path = processing_path(per_beat, "ProcessingBandRatio")
            assert continuous_path + "_frms" not in output
            assert per_beat_path + "_frms" not in output
            signed = output[continuous_path]
            assert signed.attrs["velocity_background_removal"] == "signed_rms_difference"
            simple = output[band_ratio_simple_velocity_path(continuous)][:]
            corrected_fraction = np.mean(ndi.distance_transform_edt(mask)[mask & section] > 2)
            delta_hz = np.repeat(offsets, 8) * corrected_fraction
            expected = estimation._doppler_frequency_to_velocity_mm_s(delta_hz)
            np.testing.assert_allclose(simple, expected, rtol=1e-6)
            expected_beat = per_beat_signal_analysis(simple, boundaries, 3, index_base=0)
            dataset = output[band_ratio_simple_velocity_path(per_beat)]
            np.testing.assert_array_equal(dataset[:], expected_beat.velocity_signal_per_beat)
            assert output[per_beat_path].shape == dataset.shape
            assert dataset.attrs["source_path"] == "/" + band_ratio_simple_velocity_path(continuous)

            filtered = output[band_ratio_simple_velocity_path(filtered_continuous)][:]
            np.testing.assert_array_equal(filtered, lowpass_velocity_signals(simple, dt_seconds=0.01))
            expected_filtered = per_beat_signal_analysis(filtered, boundaries, 3, index_base=0)
            np.testing.assert_array_equal(
                output[filtered_paths.velocity_signal][:], expected_filtered.velocity_signal_per_beat,
            )
            np.testing.assert_array_equal(
                output[filtered_paths.velocity_signal_band_limited][:],
                expected_filtered.velocity_signal_per_beat_band_limited,
            )
            for name, waveform in (
                ("raw", expected_filtered.velocity_signal_per_beat),
                ("bandlimited", expected_filtered.velocity_signal_per_beat_band_limited),
            ):
                rectified = np.maximum(waveform, 0)
                mean = rectified.mean(axis=1)
                metric = f"{comparison.absolute_waveform_metrics_root}/{vessel_name}/global/{name}/vmean"
                np.testing.assert_allclose(output[metric][:], mean, rtol=1e-6)
                shape_metric = f"{comparison.waveform_shape_metrics_root}/{vessel_name}/global/{name}/PI"
                np.testing.assert_allclose(output[shape_metric][:], np.ptp(rectified, axis=1) / mean, rtol=1e-6)

        continuous = schema.artery_segments.velocity_signal
        per_beat = schema.artery_per_beat.segment_velocity_signal
        continuous_path = processing_path(continuous, "ProcessingBandRatio")
        per_beat_path = processing_path(per_beat, "ProcessingBandRatio")
        assert continuous_path + "_frms" not in output
        assert per_beat_path + "_frms" not in output
        if not with_segments:
            assert band_ratio_simple_velocity_path(continuous) not in output
            assert band_ratio_simple_velocity_path(per_beat) not in output
            return
        signed = output[continuous_path][:]
        simple = output[band_ratio_simple_velocity_path(continuous)][:]
        assert np.isfinite(simple).any()
        assert np.nanmax(simple) > 0 and np.nanmin(simple) < 0
        np.testing.assert_array_equal(np.isfinite(signed), np.isfinite(simple))
        np.testing.assert_allclose(signed[:8], simple[:8] * np.sqrt(21) / 3, atol=1e-8)
        np.testing.assert_allclose(signed[8:], simple[8:] * np.sqrt(3), atol=1e-8)
        expected = per_beat_segment_analysis(simple.transpose(2, 1, 0), boundaries, 3, index_base=0)
        dataset = output[band_ratio_simple_velocity_path(per_beat)]
        np.testing.assert_array_equal(dataset[:], expected.velocity_signal_per_beat_per_segment)
        assert output[per_beat_path].shape == dataset.shape
        filtered = output[band_ratio_simple_velocity_path(schema.artery_segments.velocity_signal_filtered)][:]
        np.testing.assert_array_equal(filtered, lowpass_velocity_signals(simple, dt_seconds=0.01, axis=0))
        expected = per_beat_segment_analysis(filtered.transpose(2, 1, 0), boundaries, 3, index_base=0)
        np.testing.assert_array_equal(
            output[comparison.artery_per_beat_filtered.segment_velocity_signal][:],
            expected.velocity_signal_per_beat_per_segment,
        )
        np.testing.assert_array_equal(
            output[comparison.artery_per_beat_filtered.segment_velocity_signal_band_limited][:],
            expected.velocity_signal_per_beat_per_segment_band_limited,
        )
        assert f"{comparison.waveform_shape_metrics_root}/artery/by_segment/raw_segment/PI" in output
        assert f"{comparison.waveform_shape_metrics_root}/artery/Quadrants" in output
        assert f"{comparison.absolute_waveform_metrics_root}/artery/Quadrants" in output
        baseline = output[f"{comparison.lowrank_waveform_decomposition_root}/artery/raw/baseline/mu_acq"]
        segment_means = expected.velocity_signal_per_beat_per_segment.mean(axis=(0, 1))
        np.testing.assert_allclose(baseline[()], np.nanmedian(segment_means), rtol=1e-6)
        assert f"{comparison.lowrank_waveform_decomposition_root}/artery/Quadrants" in output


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
