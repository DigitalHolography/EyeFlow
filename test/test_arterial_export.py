"""Integration with the standard EyeFlow graph, native HD videos and EF writer."""

import json
from itertools import product
from pathlib import Path

import h5py
import numpy as np
import pytest
from PIL import Image
from scipy.interpolate import interp1d

from app_settings import UserSettings
from calculations.math import band_limit, butter_lowpass_filtfilt
from calculations.topology.arterial_masks import ArterialMasks
from input_output.output_manager import OutputManager
from input_output.readers.h5 import RawH5SourceReader
from input_output.runs.layout import HoloRunLayout
from input_output.schema import EyeFlowOutputPaths, HolodopplerSource
from input_output.schema.arterial_inputs import CHANNEL_UNITS
from input_output.schema.doppler_view import DV_ARTERY_MASK_PATH, DV_VEIN_MASK_PATH
from input_output.schema.provenance import read_dataset_attrs
from pipeline_engine.execution.run_service import resolve_run_spec
from pipeline_engine.execution.runtime import run_pipelines_to_output
from pipeline_engine.planning.dag import PipelineDAG
from pipelines import load_pipeline_catalog

SETTINGS = {
    "sampling_freq": 37000, "batch_stride": 370, "batch_size": 256,
    "pixel_pitch": [20e-6, 20e-6], "low_freq": 6000, "high_freq": 18300,
}
LOW = "band_5_3000.0_9000"
HIGH = "band_0_9e3_18000"
HARMONICS = 3  # exercise a setting distinct from the usual 12
STAGES = (
    ("Continuous", "Raw"), ("Continuous", "Filtered"),
    ("PerBeat", "Raw"), ("PerBeat", "Filtered"),
    ("PerBeat", "Raw/BandLimited"), ("PerBeat", "Filtered/BandLimited"),
)


def _recording(tmp_path: Path, centers=(23, 86, 154, 222)) -> HoloRunLayout:
    layout = HoloRunLayout.from_holo(tmp_path / "scan.holo")
    layout.holo_path.touch()
    hd_path = tmp_path / "scan/scan_HD/h5/scan_HD_output.h5"
    dv_path = tmp_path / "scan/scan_DV/h5/scan_DV.h5"
    hd_path.parent.mkdir(parents=True)
    dv_path.parent.mkdir(parents=True)
    shape = 64, 80
    artery = np.zeros(shape, dtype=bool)
    artery[28:37, 24:76] = True
    vein = np.zeros_like(artery)
    vein[43:52, 21:73] = True
    disc = np.zeros_like(artery)
    disc[27:38, 11:22] = True
    frames = np.arange(245)
    pulse = np.exp(-0.5 * ((frames[:, None] - centers) / 5) ** 2).sum(axis=1)
    constant = np.ones((frames.size, *shape), dtype=np.float32)
    width = 8.0 * constant
    width[:, vein] = 9
    width[:, artery] = (10 + 3 * pulse)[:, None]
    with h5py.File(hd_path, "w") as hd:
        hd["HD_parameters"] = json.dumps(SETTINGS)
        hd["moment0"] = constant
        hd["moment2"] = (1000 * width) ** 2
        hd[LOW] = constant
        high = 2 * constant
        high[:, vein] = 3
        high[:, artery] = (4 + pulse)[:, None]
        hd[HIGH] = high
        # The velocity workflow may use extrema. The HDR study must not.
        hd["band_2_0_2000"] = 20 * constant
        hd["band_8_18000_18400"] = 10 * constant
    with h5py.File(dv_path, "w") as dv:
        dv[DV_ARTERY_MASK_PATH] = artery
        dv[DV_VEIN_MASK_PATH] = vein
        dv["segmentation/OpticDisc/mask"] = disc
    return layout


def _check_vessel(output, layout, vessel, reference):
    path = f"Velocity/PerBeat/Segments/Raw/{vessel.capitalize()}"
    moments = output[f"ProcessingMoments/{path}"]
    bands = output[f"ProcessingBandRatio/{path}"]
    assert set(moments) & set(CHANNEL_UNITS) == {"sigma", "sigma_W", "sigma_bkg"}
    assert set(bands) & set(CHANNEL_UNITS) == {"R", "R_W", "R_bkg"}
    for key in ("t", "beat_duration_s", "beat_start_frame", "beat_stop_frame", "native_branch_labels",
                "valid_segments", "wall_mask", "lumen_mask", "branch_ids", "radius_ids"):
        np.testing.assert_array_equal(moments[key][()], bands[key][()])
    shape = moments["sigma"].shape
    assert shape[:2] == (97, 3)
    for key, unit in (("vessel_width_px", "px"), ("wall_area_fraction", "1"), ("core_area_px2", "px^2")):
        for group in (moments, bands):
            ds = group[key]
            assert ds.shape == shape[2:]
            assert list(ds.attrs["dimDesc"]) == ["k", "r"]
            assert ds.attrs["unit"] == unit
        np.testing.assert_array_equal(moments[key][()], bands[key][()])
    bilateral = moments["valid_segments"][()].astype(bool)
    has_lumen = moments["lumen_pixel_count"][()] > 0
    np.testing.assert_array_equal(np.isfinite(moments["wall_area_fraction"][()]), bilateral)
    np.testing.assert_array_equal(np.isfinite(moments["core_area_px2"][()]), has_lumen)
    for key, unit in CHANNEL_UNITS.items():
        ds = (moments if key.startswith("sigma") else bands)[key]
        assert ds.shape == shape and ds.dtype == np.float32
        attrs = read_dataset_attrs(ds)
        assert attrs["unit"] == unit and attrs["vessel"] == vessel
        assert list(attrs["dimDesc"]) == list("tbkr")
        assert not attrs["velocity_conversion_applied"]
        assert "velocity_unit" not in attrs and "velocity_conversion_coefficient" not in attrs
    for group in (moments, bands):
        assert group["wall_radius_px"][()] == 1.0
        assert group["wall_radius_px"].attrs["reference_edge"] == reference
        assert group["wall_mask"].attrs["radius_pixels"] == 1
        assert group["background_dilation_px"][()] == 2
    qc = moments["wall_mask"]
    assert qc.attrs["source"] == f"/ImageFeatures/{vessel.capitalize()}/Mask/value"
    assert set(np.unique(qc[()])) == {0, 1}
    native = qc[()].T[::-1].astype(bool)
    with h5py.File(layout.dv_h5) as dv:
        assert not np.any(native & ~dv[reference][()])
    png_root = layout.ef_dir / "png"
    with Image.open(png_root / "masks" / f"scan_sampled_inner_neighborhood_{vessel}.png") as image:
        np.testing.assert_array_equal(np.asarray(image), native.astype(np.uint8) * 255)
    for method in ("moments", "bandratio"):
        name = f"scan_seg_map_bkg_inner_neighborhood_{method}_{vessel}.png"
        with Image.open(png_root / method / name) as image:
            green = np.all(np.asarray(image.convert("RGB")) == (0, 255, 0), axis=-1)
        y, x = [((np.arange(n) + 0.5) * size / n).astype(int)
                for n, size in zip(native.shape, green.shape, strict=True)]
        np.testing.assert_array_equal(green[np.ix_(y, x)], native)
    return moments, bands


def _check_channel_layout(output, vessel, timing):
    """Check all six stages in both scopes against the continuous and beat clocks."""
    starts = timing["beat_start_frame"][()]
    durations = timing["beat_stop_frame"][()] - starts
    phase_frames = starts + (np.arange(97)[:, None] / 97) * durations
    grid = timing["valid_segments"].shape
    expected_paths = set()
    for name, unit in CHANNEL_UNITS.items():
        root = "ProcessingMoments" if name.startswith("sigma") else "ProcessingBandRatio"
        for scope in ("Global", "Segments"):
            segments = scope == "Segments"
            series = {}
            for clock, stage in STAGES:
                path = f"{root}/Velocity/{clock}/{scope}/{stage}/{vessel}/{name}"
                expected_paths.add(path)
                ds = output[path]
                attrs = read_dataset_attrs(ds)
                if clock == "Continuous":
                    shape = (245, *grid) if segments else (245,)
                    axes = ["frame", "k", "r"] if segments else ["frame"]
                else:
                    shape = (97, 3, *grid) if segments else (3, 97)
                    axes = list("tbkr") if segments else ["b", "t"]
                assert ds.shape == shape and ds.dtype == np.float32, path
                assert list(attrs["dimDesc"]) == axes, path
                assert attrs["unit"] == unit and attrs["vessel"] == vessel.lower(), path
                if name in {"sigma_W", "R_W"}:
                    assert attrs["region"] == "bilateral inner strips", path
                    assert attrs["reduction"].startswith("coverage-weighted pixel means"), path
                    if stage != "Raw":
                        source = attrs["source_path"]
                        assert source in output and source.endswith(f"/{vessel}/{name}"), path
                assert not attrs["velocity_conversion_applied"], path
                assert not {"velocity_unit", "velocity_conversion_coefficient"}.intersection(attrs), path
                if stage.startswith("Filtered"):
                    assert attrs["filter_method"] == "butterworth_filtfilt"
                    assert attrs["filter_order"] == 4 and attrs["filter_cutoff_hz"] == 15
                if stage.endswith("BandLimited"):
                    assert attrs["band_limit_harmonics"] == HARMONICS
                    assert attrs["band_limit_reconstruction"] == "matlab_magnitude"
                values = ds[()]
                # Put the phase axis first for both scopes, after checking disk layout.
                series[clock, stage] = values.T if axes == ["b", "t"] else values
                assert np.isfinite(values).any(), path

            raw = series["Continuous", "Raw"]
            filtered = butter_lowpass_filtfilt(
                raw, dt_seconds=np.float32(.01), lowpass_freq_hz=np.float32(15), order=4, axis=0,
            )
            np.testing.assert_allclose(series["Continuous", "Filtered"], filtered, rtol=2e-6)
            reference = interp1d(np.arange(245), filtered, axis=0)(phase_frames)
            np.testing.assert_allclose(series["PerBeat", "Filtered"], reference, rtol=2e-6)
            for source in ("Raw", "Filtered"):
                limited = band_limit(
                    series["PerBeat", source], harmonics=HARMONICS,
                    reconstruction="matlab_magnitude", axis=0,
                )
                np.testing.assert_allclose(
                    series["PerBeat", source + "/BandLimited"], limited, rtol=2e-6,
                )
    return expected_paths


def test_selectable_export_uses_real_timing_and_writer(tmp_path, inline_output_service):
    layout = _recording(tmp_path)
    # Give the true mask rim distinct powers. Starting at the watershed
    # labels instead would skip it and bias both inner channels.
    with h5py.File(layout.hd_h5, "r+") as hd:
        for y in (28, 36):
            hd["moment2"][:, y, 24:76] = 6000 ** 2
            hd[LOW][:, y, 24:76] = 2
            hd[HIGH][:, y, 24:76] = 3
        # A 25 Hz ripple in the arterial high band distinguishes low-pass filtering
        # from a straight copy, without changing primary-moment pulse detection.
        hd[HIGH][::4, 29:36, 24:53] += .8
        # Unequal LF weights distinguish a ratio of pooled powers from a
        # spatial average of ratios even where every local ratio is valid.
        hd[LOW][::3, 29:36, 57:76] *= 2
        hd[HIGH][::3, 29:36, 57:76] *= 2
    catalog, _ = load_pipeline_catalog()
    plan = PipelineDAG(catalog).resolve_targets(["arterial_channels"])
    assert not next(item for item in catalog if item.name == "arterial_channels").default_selected
    assert set(plan.names) == {"velocity", "topology_core", "arterial_channels"}
    path = run_pipelines_to_output(
        output_manager=OutputManager(layout), pipelines=plan.descriptors,
        target_names=plan.targets, holodoppler_h5=layout.hd_h5, dopplerview_h5=layout.dv_h5,
        settings=UserSettings(values={
            "velocity_estimation_method": "both", "band_limited_harmonics": HARMONICS,
        }),
    )
    schema = EyeFlowOutputPaths.active()
    with h5py.File(path) as output:
        assert "Processing/ArterialChannels" not in output
        result, ratios = _check_vessel(output, layout, "artery", DV_ARTERY_MASK_PATH)
        vein, vein_ratios = _check_vessel(output, layout, "vein", DV_VEIN_MASK_PATH)
        expected = _check_channel_layout(output, "Artery", result)
        expected.update(_check_channel_layout(output, "Vein", vein))
        paths = []
        output.visit(paths.append)
        actual = {
            path for path in paths if "/Velocity/" in path
            and path.rsplit("/", 1)[-1].partition("_")[0] in {"sigma", "R"}
        }
        assert sum(path.endswith("_W") for path in actual) == 48
        assert len(expected) == 144
        assert actual == expected
        # Count each native pixel only once, including at overlapping annuli.
        lumen = result["lumen_mask"][()].T[::-1].astype(bool)
        with h5py.File(layout.hd_h5) as hd:
            ph = hd[HIGH][()][:, lumen].mean(axis=1, dtype=np.float64)
            pl = hd[LOW][()][:, lumen].mean(axis=1, dtype=np.float64)
        expected_global_ratio = ph / pl
        global_bands = output["ProcessingBandRatio/Velocity/Continuous/Global"]
        np.testing.assert_allclose(global_bands["Raw/Artery/R"][()], expected_global_ratio, rtol=1e-6)
        assert np.max(np.abs(global_bands["Filtered/Artery/R"][()] - expected_global_ratio)) > .1
        for key in ("t", "beat_duration_s", "beat_start_frame", "beat_stop_frame"):
            np.testing.assert_array_equal(result[key][()], vein[key][()])
        assert not (vein["wall_mask"][()] & result["wall_mask"][()]).any()
        venous = vein["valid_segments"][()].astype(bool)
        assert venous.any()
        for name, value in (("sigma", 9), ("sigma_W", 9), ("sigma_bkg", 8)):
            np.testing.assert_allclose(vein[name][()][:, :, venous], value, atol=1e-5)
        for name, value in (("R", 3), ("R_W", 3), ("R_bkg", 2)):
            np.testing.assert_allclose(vein_ratios[name][()][:, :, venous], value, atol=1e-5)
        shape = result["sigma"].shape
        assert "upstroke" in result["beat_start_frame"].attrs["timing"]
        assert result["beat_start_frame"].attrs["detector_lowpass_hz"] == 15
        assert result["fft_size"][()] == 256
        starts = result["beat_start_frame"][()]
        stops = result["beat_stop_frame"][()]
        # The raw global ratio interpolates each pooled power before division.
        phase_frames = starts[:, None] + (stops - starts)[:, None] * (np.arange(97) / 97)
        samples = np.arange(len(ph))
        raw_global = np.interp(phase_frames, samples, ph) / np.interp(phase_frames, samples, pl)
        np.testing.assert_allclose(
            output["ProcessingBandRatio/Velocity/PerBeat/Global/Raw/Artery/R"][()],
            raw_global, rtol=1e-6,
        )
        anchors = output[schema.cardiac_cycle.systolic_peak_frame_indices][()]
        np.testing.assert_array_equal(starts, anchors[:-1])
        np.testing.assert_array_equal(stops, anchors[1:])
        np.testing.assert_allclose(result["beat_duration_s"][()], (stops - starts) / 100)
        np.testing.assert_allclose(result["t"][()], np.arange(97) / 97)
        valid = result["valid_segments"][()].astype(bool)
        assert valid.any() and valid.shape == shape[2:]
        assert result["lumen_mask"].shape == (80, 64)
        for side in ("left", "right"):
            assert (result[f"wall_{side}_pixel_count"][()][valid] > 0).all()
        rv = result["sigma"][()][:, :, valid]
        assert rv.max() > 12 and rv.min() >= 10
        # The nine arterial rows start at y=27 in the lower-left output frame.
        strips = result["wall_left_mask"][50] | result["wall_right_mask"][50]
        expected_strip = [0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0]
        np.testing.assert_array_equal(strips[26:37], expected_strip)
        np.testing.assert_array_equal(result["wall_coverage"][50, 26:37], expected_strip)
        assert "wall_qc_rgb" not in result
        qc = result["wall_mask"]
        assert qc.dtype == np.uint8 and qc.shape == (80, 64)
        assert qc.attrs["original_class"] == "bool"
        assert qc.attrs["image_origin"] == "lower_left"
        assert list(qc.attrs["dimDesc"]) == ["x", "y"]
        outer = output[schema.segmentation.artery.outer_neighborhood]
        assert outer.attrs["radius_pixels"] == 2
        for attr in ("source", "footprint", "coordinate_system", "y_axis_direction"):
            assert qc.attrs[attr] == outer.attrs[attr]
        assert set(np.unique(qc[()])) == {0, 1}
        np.testing.assert_array_equal(qc[50, 26:37], expected_strip)
        # This annulus spans three columns in all nine native rows.
        # The watershed omits the two rim rows from RV, but W samples just those rows.
        straight = valid & np.isclose(result["segment_center_x_px"][()], 46)
        assert straight.any()
        for side in ("left", "right"):
            np.testing.assert_allclose(result[f"wall_{side}_area_px2"][()][straight], 3)
        np.testing.assert_allclose(result["vessel_width_px"][()][straight], 9)
        np.testing.assert_allclose(result["wall_area_fraction"][()][straight], 2 / 9)
        np.testing.assert_allclose(result["core_area_px2"][()][straight], (9 - 2) * 3)
        np.testing.assert_allclose(result["sigma_W"][()][:, :, straight], 6, rtol=1e-6)
        np.testing.assert_allclose(ratios["R_W"][()][:, :, straight], 3 / 2, rtol=1e-6)
        np.testing.assert_allclose(result["sigma_bkg"][()][:, :, valid], 8)
        np.testing.assert_allclose(ratios["R_bkg"][()][:, :, valid], 2)
        ratio = ratios["R"][()][:, :, valid]
        assert ratio.max() > 4.9 and ratio.min() >= 4


@pytest.fixture
def native_hd(tmp_path):
    with h5py.File(tmp_path / "fixture.h5", "w") as hd:
        hd["HD_parameters"] = json.dumps(SETTINGS)
        for name in ("moment0", "moment2", LOW, HIGH):
            hd[name] = np.ones((5, 2, 4))
        yield hd, HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))


@pytest.mark.parametrize("change, message", [
    ({"high_freq": 18000}, "18300"),
    ({"skip_every": 2}, "Nyquist"),
    ({"sampling_freq": 38400}, "18300 Hz"),
    ({"sampling_freq": 36864}, "18000 Hz"),
    ({"batch_stride": 0}, "stride"),
    ({"batch_stride": 37.5}, "stride"),
    ({"batch_size": None}, "batch_size"),
    ({"welch_enabled": True}, "welch_batch_size"),
    ({"batch_size": 2}, "no bins"),
    ({"skip_every": 1.5}, "skip_every"),
    ({"spectral_sampling_freq_hz": 36800, "skip_every": 1}, "Inconsistent"),
])
def test_incompatible_inputs_cannot_masquerade_as_draft_windows(native_hd, change, message):
    hd, source = native_hd
    hd["HD_parameters"][()] = json.dumps({**SETTINGS, **change})
    with pytest.raises(ValueError, match=message):
        source.arterial_powers()


def test_explicit_moment_range_is_used_as_a_pair(native_hd):
    hd, source = native_hd
    hd["HD_parameters"][()] = json.dumps({**SETTINGS, "high_freq": 18000})
    hd["moment0_range_1_6000_18300"] = np.ones((5, 2, 4))
    with pytest.raises(KeyError, match="moment2_range"):
        source.arterial_powers()
    hd["moment2_range_1_6000_18300"] = np.ones((5, 2, 4))
    assert [ds.name for ds in source.input_datasets("arterial_powers")] == [
        "/moment0_range_1_6000_18300", "/moment2_range_1_6000_18300", "/" + LOW, "/" + HIGH,
    ]


def test_missing_or_ambiguous_band_never_falls_back_to_wider_range(native_hd):
    hd, source = native_hd
    hd["band_9_9000_18000"] = np.ones((5, 2, 4))
    with pytest.raises(ValueError, match="exactly one"):
        source.arterial_powers()
    del hd[HIGH]
    hd.move("band_9_9000_18000", "band_9_9000_18200")
    with pytest.raises(ValueError, match="exactly one"):
        source.arterial_powers()

    hd.move("band_9_9000_18200", "band_9_9000_18000")
    del hd[LOW]
    hd[LOW] = np.ones((4, 2, 4))
    with pytest.raises(ValueError, match="aligned"):
        source.arterial_powers()


def test_additional_range_requires_matching_timing_videos(native_hd):
    hd, source = native_hd
    hd["HD_parameters"][()] = json.dumps({**SETTINGS, "high_freq": 18000})
    hd["moment0_range_1_6000_18300"] = np.ones((5, 2, 4))
    hd["moment2_range_1_6000_18300"] = np.ones((5, 2, 4))
    del hd["moment2"]
    with pytest.raises(KeyError, match="moment2"):
        source.arterial_powers()
    hd["moment2"] = np.ones((6, 2, 4))
    with pytest.raises(ValueError, match="timing moments"):
        source.arterial_powers()


def test_preflight_validates_headers_before_replacing_previous_output(tmp_path):
    layout = _recording(tmp_path)
    catalog, _ = load_pipeline_catalog()
    args = dict(input_paths=[layout.holo_path], target_names=["arterial_channels"], pipelines=catalog)
    assert resolve_run_spec(**args).requests[0].hd_h5 == layout.hd_h5
    layout.ef_dir.mkdir(parents=True, exist_ok=True)
    previous = layout.ef_dir / "previous.txt"
    previous.write_text("retained")
    with h5py.File(layout.hd_h5, "r+") as hd:
        hd["HD_parameters"][()] = json.dumps({**SETTINGS, "high_freq": 18000})
    with pytest.raises(ValueError, match="Invalid arterial channel input.*18300"):
        resolve_run_spec(**args)
    assert previous.read_text() == "retained"


def test_preflight_guards_the_bandratio_only_dependency(tmp_path):
    layout = _recording(tmp_path)
    catalog, _ = load_pipeline_catalog()
    args = dict(input_paths=[layout.holo_path], target_names=["arterial_channels"], pipelines=catalog)
    with h5py.File(layout.hd_h5, "r+") as hd:
        # Valid study videos, but an unusable band pair for the legacy
        # physical velocity workflow if it is the only selected method.
        del hd["band_2_0_2000"]
        hd["band_2_0_2000"] = np.ones((3, 5, 6))
    with pytest.raises(ValueError, match="Select doppler_moments"):
        resolve_run_spec(**args, settings=UserSettings(values={"velocity_estimation_method": "bandratio"}))
    assert resolve_run_spec(
        **args, settings=UserSettings(values={"velocity_estimation_method": "doppler_moments"}),
    ).requests[0].hd_h5 == layout.hd_h5


@pytest.mark.parametrize("selection, completed, other", [
    ("doppler_moments", "doppler_moments", "ProcessingBandRatio"),
    ("bandratio", "frequency_bands", "ProcessingMoments"),
])
def test_suspected_missed_beat_keeps_timing_but_marks_all_channels_missing(
    tmp_path, inline_output_service, selection, completed, other,
):
    layout = _recording(tmp_path, centers=(22, 62, 102, 182, 222))
    catalog, _ = load_pipeline_catalog()
    plan = PipelineDAG(catalog).resolve_targets(["arterial_channels"])
    path = run_pipelines_to_output(
        output_manager=OutputManager(layout), pipelines=plan.descriptors,
        target_names=plan.targets, holodoppler_h5=layout.hd_h5, dopplerview_h5=layout.dv_h5,
        settings=UserSettings(values={"velocity_estimation_method": selection}),
    )
    with h5py.File(path) as output:
        assert list(output.attrs["execution_variants_completed"]) == [completed]
        assert f"{other}/Velocity/PerBeat/Segments/Raw/ArterySignal" not in output
        assert "velocity_unit" not in output[other].attrs
        for vessel in ("Artery", "Vein"):
            for root, prefix in (("ProcessingMoments", "sigma"), ("ProcessingBandRatio", "R")):
                result = output[f"{root}/Velocity/PerBeat/Segments/Raw/{vessel}"]
                np.testing.assert_array_equal(result["suspected_missed_beat"][()], [0, 0, 1, 0])
                np.testing.assert_allclose(result["beat_duration_s"][()], [.4, .4, .8, .4])
                start, stop = result["beat_start_frame"][2], result["beat_stop_frame"][2]
                names = (prefix, prefix + "_W", prefix + "_bkg")
                for scope, (clock, stage), name in product(("Segments", "Global"), STAGES, names):
                    path = f"{root}/Velocity/{clock}/{scope}/{stage}/{vessel}/{name}"
                    values = output[path][()]
                    if clock == "Continuous":
                        interval = values[start:stop].reshape(stop - start, -1)
                        assert np.isfinite(interval).any(axis=1).all(), path
                    else:
                        beats = np.swapaxes(values, 0, 1) if scope == "Segments" else values
                        missing = np.isnan(beats.reshape(4, -1)).all(axis=1)
                        np.testing.assert_array_equal(missing, [False, False, True, False])


@pytest.mark.parametrize("reason", ["empty_vein", "disc_fallback"])
def test_missing_venous_geometry_preserves_artery_and_skips_venous_outputs(
    tmp_path, inline_output_service, reason,
):
    layout = _recording(tmp_path)
    with h5py.File(layout.dv_h5, "r+") as dv:
        if reason == "empty_vein":
            dv[DV_VEIN_MASK_PATH][:] = False
        else:
            del dv["segmentation/OpticDisc/mask"]
            # The 1.921 mm fallback disc needs to fit inside this small synthetic image.
            with h5py.File(layout.hd_h5, "r+") as hd:
                hd["HD_parameters"][()] = json.dumps({**SETTINGS, "pixel_pitch": [150e-6, 150e-6]})
    catalog, _ = load_pipeline_catalog()
    plan = PipelineDAG(catalog).resolve_targets(["arterial_channels"])
    path = run_pipelines_to_output(
        output_manager=OutputManager(layout), pipelines=plan.descriptors,
        target_names=plan.targets, holodoppler_h5=layout.hd_h5, dopplerview_h5=layout.dv_h5,
        settings=UserSettings(values={"velocity_estimation_method": "doppler_moments"}),
    )
    with h5py.File(path) as output:
        for root, signal in (("ProcessingMoments", "sigma"), ("ProcessingBandRatio", "R")):
            base = output[f"{root}/Velocity/PerBeat/Segments/Raw"]
            assert "Vein" not in base
            assert np.isfinite(base["Artery"][signal][()]).any()
    assert not list((layout.ef_dir / "png").rglob("*sampled_inner_neighborhood_vein.png"))


def test_sampled_wall_mask_unites_overlapping_sides_and_excludes_unilateral_segments():
    # The third segment has one-sided evidence. Its pixel stays zero.
    artery = np.zeros((3, 8), dtype=bool)
    artery[1, 1:7] = True
    left, right = np.empty((1, 3), dtype=object), np.empty((1, 3), dtype=object)
    left[0] = [np.array([9]), np.array([10]), np.array([12])]
    right[0] = [np.array([10]), np.array([11]), np.empty(0, dtype=int)]
    masks = ArterialMasks(left, left, right, artery.astype(float) * .3, 2.)
    expected = np.zeros_like(artery)
    expected[1, 1:4] = True
    assert masks.sampled_wall_mask.dtype == bool
    np.testing.assert_array_equal(masks.sampled_wall_mask, expected)
