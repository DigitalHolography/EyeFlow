import json
import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import patch

import h5py
import numpy as np
import pytest
from PIL import Image
from scipy import ndimage as ndi

from app_settings import UserSettings
from calculations.blood_flow_velocity.signal_analysis.cardiac_cycle import (
    SuspectedMissedBeatGap,
)
from calculations.blood_flow_velocity.signal_analysis.per_beat.signal import per_beat_signal_analysis
from input_output.output_manager import OutputManager
from input_output.runs.layout import HoloRunLayout
from input_output.schema import EyeFlowOutputPaths
from input_output.schema.doppler_view import (
    DV_ARTERY_MASK_PATH, DV_CONFIG_FILENAME, DV_VEIN_MASK_PATH,
)
from input_output.schema.eyeflow_output import processing_path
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
from pipelines.velocity_analysis.artifacts.figures import correlation, export, flow_maps, frequency_maps
from utils.logger import Logger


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
    bands_available = has_bands and not invalid_bands
    bandratio_selected = bands_available and selection != "doppler_moments"
    background_products = (
        # ("ImageFeatures", "Inner_bkg", bands_available, "frequency_bands", "ProcessingBandRatio", 2.0),
        ("ImageFeatures", "Outer_bkg", has_moments, "doppler_moments", "ProcessingMoments", 2000.0),
        ("ProcessingBandRatio/ImageFeatures", "Outer_bkg", bandratio_selected,
         "frequency_bands", "ProcessingBandRatio", 2.0),
    )
    with h5py.File(output_path) as output:
        for root in ("ProcessingMoments", "ProcessingBandRatio"):
            if root in output:
                attrs = output[root].attrs
                assert attrs["vessel_size_correction"] == "disabled"
                assert attrs["pixel_pitch_source"] == "Holodoppler HD_parameters.pixel_pitch"
                assert attrs["pixel_pitch_m"] == pytest.approx(20e-6)
        for vessel, vessel_mask in (("Artery", artery), ("Vein", vein)):
            # inner_keys = [key for key in output[f"/ImageFeatures/{vessel}"] if key.startswith("Inner_bkg")]
            # assert inner_keys == (["Inner_bkg"] if bands_available else [])
            for group, name, available, method, root, frequency in background_products:
                path = f"/{group}/{vessel}/{name}"
                if not available:
                    assert path not in output
                    continue
                dataset = output[path]
                data = dataset[()]
                # if name == "Inner_bkg":
                #     footprint = ndi.distance_transform_edt(vessel_mask) > 2
                # else:
                #     footprint = ndi.distance_transform_edt(~vessel_mask) <= 2
                footprint = ndi.distance_transform_edt(~vessel_mask) <= 2
                footprint = footprint[::-1].T
                np.testing.assert_array_equal(np.isfinite(data), footprint)
                assert np.all(np.isnan(data[~footprint]))
                assert dataset.dtype == np.float32
                assert dataset.compression == "gzip"
                assert dataset.shuffle
                assert np.isnan(dataset.fillvalue)
                assert dataset.attrs["unit"] == "Hz"
                assert read_dataset_attrs(dataset)["velocity_estimation_method"] == method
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
        assert band_attrs["velocity_background_mask_operation"] == "dilation"
        assert band_attrs["velocity_background_mask_radius_px"] == 2
        assert "velocity_background_mask_dilation_radius_px" not in band_attrs
        assert band_attrs["velocity_inpainting_working_peak"] == 1000.0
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


@pytest.mark.parametrize(("has_artery", "has_vein", "has_disc"), [
    (True, False, True),
    (False, False, True),
    (True, True, False),
])
@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_velocity_logs_empty_dopplerview_masks_and_skips_paired_plots(
    tmp_path, inline_output_service, monkeypatch, has_artery, has_vein, has_disc,
):
    hd_path = tmp_path / "HD.h5"
    dv_path = tmp_path / "DV.h5"
    artery = np.zeros((40, 40), dtype=bool)
    artery[18:23, 26:33] = has_artery
    vein = np.zeros_like(artery)
    vein[18:23, 7:14] = has_vein
    disc = np.zeros_like(artery)
    disc[18:23, 18:23] = True
    low = np.ones((32, *artery.shape), dtype=np.float32)
    high = 2 * low
    high[:, 20, 29] = 5 + np.sin(np.arange(low.shape[0]) / 4)
    with h5py.File(hd_path, "w") as hd:
        hd["HD_parameters"] = json.dumps({
            "sampling_freq": 100, "batch_stride": 1, "pixel_pitch": [20e-6, 20e-6],
        })
        hd["moment0"] = hd[HD_BAND_LF_PATH] = low
        hd["moment2"] = high**2
        hd[HD_BAND_HF_PATH] = high
    with h5py.File(dv_path, "w") as dv:
        dv[DV_ARTERY_MASK_PATH] = artery
        dv[DV_VEIN_MASK_PATH] = vein
        if has_disc:
            dv["segmentation/OpticDisc/mask"] = disc

    catalog, _ = load_pipeline_catalog()
    names = {"velocity", "topology_core", "velocity_analysis"}
    monkeypatch.setattr(export, "EXPORTERS", (correlation._export_correlation_plots,))
    messages = []
    with Logger.capture_messages(messages.append):
        path = run_pipelines_to_output(
            output_manager=OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo")),
            pipelines=[entry for entry in catalog if entry.name in names],
            pipeline_options={"velocity_analysis": ()},
            holodoppler_h5=hd_path,
            dopplerview_h5=dv_path,
            settings=UserSettings(values={"velocity_estimation_method": "both"}),
        )

    for vessel, present in (("artery", has_artery), ("vein", has_vein)):
        mask_warning = f"DopplerView {vessel} mask is empty."
        warnings = [message for message in messages if mask_warning in message]
        assert len(warnings) == (0 if present else 1)
        assert all(message.startswith("[WARNING]") for message in warnings)
    skipped = [
        message for message in messages if "Skipping arterial/venous correlation and transfer PNGs" in message
    ]
    assert len(skipped) == 2
    assert all("the vein velocity signal has no finite samples" in message for message in skipped)
    if not has_artery:
        assert all("the artery velocity signal has no finite samples" in message for message in skipped)
    assert not any("Failed pulse PNG exporter" in message for message in messages)

    schema = EyeFlowOutputPaths.active()
    with h5py.File(path) as output:
        for root in ("ProcessingMoments", "ProcessingBandRatio"):
            artery_signal = output[processing_path(schema.analysis.retinal_artery_velocity_signal, root)][:]
            vein_signal = output[processing_path(schema.analysis.retinal_vein_velocity_signal, root)][:]
            assert np.isfinite(artery_signal).all() if has_artery else np.isnan(artery_signal).all()
            assert np.isnan(vein_signal).all()


@pytest.mark.parametrize(
    ("pitch_source", "mode", "coefficient"),
    [("optic_disc", "default", 8.0), ("hd", "experimental", 2.0 / 0.76)],
)
def test_band_ratio_publishes_signed_rms_velocity_products(
    tmp_path, inline_output_service, monkeypatch, pitch_source, mode, coefficient,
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
            "sampling_freq": 100, "batch_stride": 1,
            "pixel_pitch": [21e-6 if pitch_source == "optic_disc" else 20e-6, 20e-6],
            "band_roles": {"low": HD_BAND_LF_PATH, "high": HD_BAND_HF_PATH},
        })
        hd[HD_BAND_LF_PATH] = low
        hd[HD_BAND_HF_PATH] = high
    with h5py.File(dv_path, "w") as dv:
        dv[DV_ARTERY_MASK_PATH] = vessel
        dv[DV_VEIN_MASK_PATH] = vein
        dv["segmentation/OpticDisc/mask"] = disc

    # A constant known fill isolates the correction and sampling from OpenCV's numerical drift.
    def inpaint(source, mask, measured_peak, working_peak):
        return np.where(mask, np.float32(2), source)

    monkeypatch.setattr(estimation, "_telea_inpaint_at_working_scale", inpaint)
    monkeypatch.setattr(velocity_analysis_runner, "_export_pulse_pngs", lambda *args: None)
    catalog, _ = load_pipeline_catalog()
    names = {
        "velocity", "topology_core", "velocity_analysis", "waveform_shape_metrics",
        "absolute_waveform_metrics", "lowrank_waveform_decomposition",
    }
    descriptors = [entry for entry in catalog if entry.name in names]
    path = run_pipelines_to_output(
        output_manager=OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo")),
        pipelines=descriptors,
        pipeline_options={
            "velocity_analysis": ("segments",),
            "waveform_shape_metrics": ("segments", "quadrants"),
            "absolute_waveform_metrics": ("segments", "quadrants"),
            "lowrank_waveform_decomposition": ("quadrants",),
        },
        holodoppler_h5=hd_path,
        dopplerview_h5=dv_path,
        settings=UserSettings(values={
            "velocity_estimation_method": "bandratio",
            "band_limited_harmonics": 3,
            "pixel_pitch_source": pitch_source,
            "velocity_conversion_mode": mode,
            "bvr_vessel_size_correction": True,
        }),
    )
    schema = EyeFlowOutputPaths.active()
    band_root = "ProcessingBandRatio"
    with h5py.File(path) as output:
        camera_pitch = output["Meta/PixelPitchCamera_m"]
        np.testing.assert_allclose(
            camera_pitch[:], [20e-6, 21e-6 if pitch_source == "optic_disc" else 20e-6],
        )
        assert camera_pitch.attrs["unit"] == "m"
        assert camera_pitch.attrs["source_axis_order"] == "yx"
        assert camera_pitch.attrs["source_axis_order_assumed"]
        used_pitch = output["ImageFeatures/PixelPitchImage_m"]
        expected_pitch = 1.921e-3 / 9 if pitch_source == "optic_disc" else 20e-6
        assert used_pitch[()] == pytest.approx(expected_pitch)
        workflow_attrs = output[band_root].attrs
        assert workflow_attrs["pixel_pitch_source"] == used_pitch.attrs["source"]
        assert workflow_attrs["pixel_pitch_m"] == used_pitch[()]
        assert workflow_attrs["vessel_size_correction"] == "sqrt_diameter_over_0.08_mm"
        assert "Meta/PixelPitch_m" not in output
        assert "Segmentation" not in output
        assert workflow_attrs["velocity_conversion_mode"] == mode
        assert workflow_attrs["velocity_conversion_coefficient"] == coefficient
        boundaries = output[processing_path(
            schema.cardiac_cycle.systolic_peak_frame_indices, band_root,
        )][:]
        for vessel_name, frequencies in (("artery", (5, 1)), ("vein", (4, 0.5))):
            continuous = getattr(schema.analysis, f"retinal_{vessel_name}_velocity_signal")
            filtered_continuous = getattr(schema.analysis, f"retinal_{vessel_name}_velocity_signal_filtered")
            per_beat = getattr(schema, f"{vessel_name}_per_beat").velocity_signal
            signed = output[processing_path(continuous, band_root)][:]
            positive_hz, negative_hz = frequencies
            delta_hz = (np.sqrt(positive_hz**2 - 2**2), -np.sqrt(2**2 - negative_hz**2))
            expected = np.repeat(delta_hz, 8) * coefficient * 8.52e-7 * 1e3
            np.testing.assert_allclose(signed, expected, rtol=1e-6)
            expected_beat = per_beat_signal_analysis(signed, boundaries, 3, index_base=0)
            dataset = output[processing_path(per_beat, band_root)]
            assert read_dataset_attrs(dataset)["velocity_conversion_mode"] == mode
            np.testing.assert_array_equal(dataset[:], expected_beat.velocity_signal_per_beat)
            assert dataset.attrs["source_path"] == processing_path(continuous, band_root)
            filtered = output[processing_path(filtered_continuous, band_root)][:]
            np.testing.assert_array_equal(filtered, lowpass_velocity_signals(signed, dt_seconds=0.01))

        for product in (
            schema.analysis.velocity_map_avg_masked,
            schema.artery_segments.velocity_signal,
            schema.artery_per_beat.segment_velocity_signal,
            schema.waveform_shape_metrics_root,
            schema.absolute_waveform_metrics_root,
            schema.lowrank_waveform_decomposition_root,
        ):
            assert processing_path(product, band_root) in output
        assert output[band_root].visit(lambda name: name if name.endswith("_simple") else None) is None


@pytest.mark.parametrize("selection", ["both", "doppler_moments", "bandratio"])
def test_vessel_overlay_pngs_match_the_workflow_neighborhood_masks(
    tmp_path, inline_output_service, monkeypatch, selection,
):
    shape = (32, 48)
    artery = np.zeros(shape, dtype=bool)
    artery[8:17, 26:39] = True
    vein = np.zeros_like(artery)
    vein[18:26, 10:21] = True
    disc = np.zeros_like(artery)
    disc[13:18, 22:27] = True
    frames = np.ones((16, *shape), dtype=np.float32)
    flat_field = np.zeros_like(frames)
    flat_field[:, 6:-6, 6:-6] = 1
    hd_path, dv_path = tmp_path / "HD.h5", tmp_path / "DV.h5"
    with h5py.File(hd_path, "w") as hd:
        hd["HD_parameters"] = json.dumps({
            "sampling_freq": 100, "batch_stride": 1, "pixel_pitch": [20e-6, 20e-6],
        })
        hd["moment0"] = frames
        hd["moment2"] = 4e6 * frames
        hd["moment0ff"] = flat_field
        hd[HD_BAND_LF_PATH] = frames
        hd[HD_BAND_HF_PATH] = 2 * frames
    with h5py.File(dv_path, "w") as dv:
        dv[DV_ARTERY_MASK_PATH] = artery
        dv[DV_VEIN_MASK_PATH] = vein
        dv["segmentation/OpticDisc/mask"] = disc

    monkeypatch.setattr(export, "EXPORTERS", (
        frequency_maps._export_frequency_maps, flow_maps._export_flow_maps,
    ))
    monkeypatch.setattr(export, "export_cross_section_profile_artifacts", lambda *_: [])
    reduce_background = velocity_analysis_runner.temporal_mean_image
    background_reads = []

    def count_background_read(volume):
        background_reads.append(volume.name)
        return reduce_background(volume)

    monkeypatch.setattr(velocity_analysis_runner, "temporal_mean_image", count_background_read)
    layout = HoloRunLayout.from_holo(tmp_path / "scan.holo")
    catalog, _ = load_pipeline_catalog()
    run_pipelines_to_output(
        output_manager=OutputManager(layout),
        pipelines=[item for item in catalog if item.name in {"velocity", "topology_core", "velocity_analysis"}],
        target_names=("velocity_analysis",), pipeline_options={"velocity_analysis": ()},
        holodoppler_h5=hd_path, dopplerview_h5=dv_path,
        settings=UserSettings(values={"velocity_estimation_method": selection}),
    )
    assert background_reads == ["/moment0ff"]

    png_root = layout.ef_dir / "png"
    for png in png_root.rglob("*.png"):
        eps = layout.ef_dir / "eps" / png.relative_to(png_root).with_suffix(".eps")
        with eps.open("rb") as stream:
            assert stream.readline().startswith(b"%!PS-Adobe")
    workflows = {
        "both": ("moments", "bandratio"),
        "doppler_moments": ("moments",),
        "bandratio": ("bandratio",),
    }[selection]
    assert set(png_root.rglob("scan_*seg_map_bkg*neighborhood*.png")) == {
        png_root / workflow / f"scan_seg_map_bkg_outer_neighborhood_{workflow}_{vessel}.png"
        for workflow in workflows for vessel in ("artery", "vein")
    }
    for workflow in workflows:
        png_dir = png_root / workflow
        eps_dir = layout.ef_dir / "eps" / workflow
        with Image.open(png_dir / f"scan_f_map_colorbar_{workflow}.png") as colorbar:
            assert colorbar.width > colorbar.height
        assert (eps_dir / f"scan_f_map_colorbar_{workflow}.eps").read_bytes().startswith(b"%!PS-Adobe")
        for vessel in ("artery", "vein"):
            with Image.open(png_dir / f"scan_{vessel}_seg_map_bkg_{workflow}.png") as image:
                original = np.asarray(image.convert("RGB"))
            overlay_name = f"scan_seg_map_bkg_outer_neighborhood_{workflow}_{vessel}.png"
            with Image.open(png_dir / overlay_name) as image:
                overlay = np.asarray(image.convert("RGB"))
            assert original.shape == overlay.shape
            for image in (original, overlay):
                assert not np.any(image[[0, -1], :, :])
                assert not np.any(image[:, [0, -1], :])
            green = np.all(overlay == (0, 255, 0), axis=-1)
            assert green.any()
            np.testing.assert_array_equal(overlay[~green], original[~green])
            centers_y = ((np.arange(shape[0]) + 0.5) * green.shape[0] / shape[0]).astype(int)
            centers_x = ((np.arange(shape[1]) + 0.5) * green.shape[1] / shape[1]).astype(int)
            with Image.open(png_root / "masks" / f"scan_outer_neighborhood_{vessel}.png") as image:
                expected = np.asarray(image) > 0
            np.testing.assert_array_equal(green[np.ix_(centers_y, centers_x)], expected)
            for name in (
                f"scan_histogramVelocity{vessel}_colorbar_{workflow}",
                f"scan_colorbar_v_{vessel.capitalize()}_{workflow}",
            ):
                with Image.open(png_dir / f"{name}.png") as colorbar:
                    assert colorbar.width > colorbar.height
                eps = eps_dir / f"{name}.eps"
                assert eps.read_bytes().startswith(b"%!PS-Adobe")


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
