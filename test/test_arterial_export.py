"""Integration with the standard EyeFlow graph, native HD videos and EF writer."""

import json
from pathlib import Path

import h5py
import numpy as np
import pytest

from app_settings import UserSettings
from calculations.topology.arterial_masks import ArterialMasks
from input_output.output_manager import OutputManager
from input_output.readers.h5 import RawH5SourceReader
from input_output.runs.layout import HoloRunLayout
from input_output.schema import EyeFlowOutputPaths, HolodopplerSource
from input_output.schema.arterial_inputs import CHANNEL_UNITS
from input_output.schema.doppler_view import DV_ARTERY_MASK_PATH, DV_VEIN_MASK_PATH
from pipeline_engine.execution.run_service import resolve_run_spec
from pipeline_engine.execution.runtime import run_pipelines_to_output
from pipeline_engine.planning.dag import PipelineDAG
from pipelines import load_pipeline_catalog
from pipelines.arterial_channels.outputs import _wall_qc_image

SETTINGS = {
    "sampling_freq": 37000, "batch_stride": 370, "batch_size": 256,
    "pixel_pitch": [20e-6, 20e-6], "low_freq": 6000, "high_freq": 18300,
}
LOW = "band_5_3000.0_9000"
HIGH = "band_0_9e3_18000"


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
    vein[43:47, 21:73] = True
    disc = np.zeros_like(artery)
    disc[27:38, 11:22] = True
    frames = np.arange(245)
    pulse = np.exp(-0.5 * ((frames[:, None] - centers) / 5) ** 2).sum(axis=1)
    constant = np.ones((frames.size, *shape), dtype=np.float32)
    width = 8.0 * constant
    width[:, artery] = (10 + 3 * pulse)[:, None]
    with h5py.File(hd_path, "w") as hd:
        hd["HD_parameters"] = json.dumps(SETTINGS)
        hd["moment0"] = constant
        hd["moment2"] = (1000 * width) ** 2
        hd[LOW] = constant
        high = 2 * constant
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


def test_selectable_export_uses_real_timing_and_writer(tmp_path, inline_output_service):
    layout = _recording(tmp_path)
    # Give the true mask rim distinct powers. Starting at the watershed
    # labels instead would skip it and bias both inner channels.
    with h5py.File(layout.hd_h5, "r+") as hd:
        for y in (28, 36):
            hd["moment2"][:, y, 24:76] = 6000 ** 2
            hd[LOW][:, y, 24:76] = 2
            hd[HIGH][:, y, 24:76] = 3
    catalog, _ = load_pipeline_catalog()
    plan = PipelineDAG(catalog).resolve_targets(["arterial_channels"])
    assert not next(item for item in catalog if item.name == "arterial_channels").default_selected
    assert set(plan.names) == {"velocity", "topology_core", "arterial_channels"}
    path = run_pipelines_to_output(
        output_manager=OutputManager(layout), pipelines=plan.descriptors,
        target_names=plan.targets, holodoppler_h5=layout.hd_h5, dopplerview_h5=layout.dv_h5,
        settings=UserSettings(values={"velocity_estimation_method": "both"}),
    )
    schema = EyeFlowOutputPaths.active()
    with h5py.File(path) as output:
        result = output[schema.arterial_channels_root]
        shape = result["sigma"].shape
        assert shape[:2] == (97, 3)
        for key, unit in CHANNEL_UNITS.items():
            ds = result[key]
            assert ds.shape == shape
            assert ds.attrs["unit"] == unit
            assert list(ds.attrs["dimDesc"]) == list("tbkr")
        assert "upstroke" in result["beat_start_frame"].attrs["timing"]
        assert result["beat_start_frame"].attrs["detector_lowpass_hz"] == 15
        assert result["fft_size"][()] == 256
        starts = result["beat_start_frame"][()]
        stops = result["beat_stop_frame"][()]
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
        assert result["wall_radius_px"][()] == 2.0
        assert result["wall_radius_px"].attrs["reference_edge"] == DV_ARTERY_MASK_PATH
        assert result["background_dilation_px"][()] == 2
        # The nine arterial rows start at y=27 in the lower-left output frame.
        strips = result["wall_left_mask"][50] | result["wall_right_mask"][50]
        expected_strip = [0, 1, 1, 0, 0, 0, 0, 0, 1, 1, 0]
        np.testing.assert_array_equal(strips[26:37], expected_strip)
        np.testing.assert_array_equal(result["wall_coverage"][50, 26:37], expected_strip)
        qc = result["wall_qc_rgb"]
        assert qc.dtype == np.uint8 and qc.shape == (64, 80, 3)
        assert qc.attrs["CLASS"] == b"IMAGE"
        assert qc.attrs["IMAGE_VERSION"] == b"1.2"
        assert qc.attrs["IMAGE_SUBCLASS"] == b"IMAGE_TRUECOLOR"
        assert qc.attrs["INTERLACE_MODE"] == b"INTERLACE_PIXEL"
        for key in ("CLASS", "IMAGE_VERSION", "IMAGE_SUBCLASS", "INTERLACE_MODE"):
            dtype = qc.attrs.get_id(key).get_type()
            assert dtype.get_strpad() == h5py.h5t.STR_NULLTERM
            assert dtype.get_size() == len(qc.attrs[key]) + 1
        assert list(qc.attrs["dimDesc"]) == ["y", "x", "rgb"]
        assert qc.attrs["origin"] == "upper_left"
        assert qc.attrs["source_mask"] == DV_ARTERY_MASK_PATH
        assert qc.attrs["wall_radius_px"] == 2.0
        # The raster must recover the full raw mask even beyond sampled annuli.
        with h5py.File(layout.dv_h5) as dv:
            np.testing.assert_array_equal(qc[()].any(axis=2), dv[DV_ARTERY_MASK_PATH][()])
        np.testing.assert_array_equal(qc[28:30, 50], [[0, 214, 245]] * 2)
        np.testing.assert_array_equal(qc[30:35, 50], [[110, 110, 110]] * 5)
        np.testing.assert_array_equal(qc[35:37, 50], [[255, 181, 35]] * 2)
        np.testing.assert_array_equal(qc[43, 50], [0, 0, 0])  # vein
        # This annulus samples three pixels in each of the four rows.
        straight = valid & np.isclose(result["segment_center_x_px"][()], 46)
        assert straight.any()
        for side in ("left", "right"):
            assert (result[f"wall_{side}_area_px2"][()][straight] == 6).all()
        expected = np.sqrt((36 + result["sigma"][()][:, :, straight] ** 2) / 2)
        np.testing.assert_allclose(result["sigma_I"][()][:, :, straight], expected, rtol=1e-6)
        np.testing.assert_allclose(result["sigma_bkg"][()][:, :, valid], 8)
        np.testing.assert_allclose(result["R_bkg"][()][:, :, valid], 2)
        ratio = result["R"][()][:, :, valid]
        assert ratio.max() > 4.9 and ratio.min() >= 4
        expected = (3 + result["R"][()][:, :, straight]) / (2 + 1)
        np.testing.assert_allclose(result["R_I"][()][:, :, straight], expected, rtol=1e-6)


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


def test_suspected_missed_beat_keeps_timing_but_marks_all_channels_missing(
    tmp_path, inline_output_service,
):
    layout = _recording(tmp_path, centers=(22, 62, 102, 182, 222))
    catalog, _ = load_pipeline_catalog()
    plan = PipelineDAG(catalog).resolve_targets(["arterial_channels"])
    path = run_pipelines_to_output(
        output_manager=OutputManager(layout), pipelines=plan.descriptors,
        target_names=plan.targets, holodoppler_h5=layout.hd_h5, dopplerview_h5=layout.dv_h5,
        settings=UserSettings(values={"velocity_estimation_method": "doppler_moments"}),
    )
    with h5py.File(path) as output:
        result = output[EyeFlowOutputPaths.active().arterial_channels_root]
        np.testing.assert_array_equal(result["suspected_missed_beat"][()], [0, 0, 1, 0])
        np.testing.assert_allclose(result["beat_duration_s"][()], [.4, .4, .8, .4])
        for name in CHANNEL_UNITS:
            values = result[name][()]
            assert np.isnan(values[:, 2]).all()
            assert np.isfinite(values[:, [0, 1, 3]]).any(axis=(0, 2, 3)).all()


def test_qc_shows_only_bilateral_samples_and_preserves_overlapping_sides():
    # The third segment has one-sided evidence. Its pixel stays gray.
    artery = np.zeros((3, 8), dtype=bool)
    artery[1, 1:7] = True
    left, right = np.empty((1, 3), dtype=object), np.empty((1, 3), dtype=object)
    left[0] = [np.array([9]), np.array([10]), np.array([12])]
    right[0] = [np.array([10]), np.array([11]), np.empty(0, dtype=int)]
    masks = ArterialMasks(left, left, right, artery.astype(float) * .3, 2.)
    overlay = _wall_qc_image(masks, artery)
    rgb, attrs = overlay.data, overlay.attrs
    palette = dict(zip(attrs["legend"], attrs["legend_rgb"], strict=True))
    np.testing.assert_array_equal(rgb[1], [
        palette["background"], palette["left"], palette["both sides across segments"],
        palette["right"], palette["artery"], palette["artery"], palette["artery"],
        palette["background"],
    ])
    np.testing.assert_array_equal(rgb.any(axis=2), artery)
    artery[1, 1] = False
    with pytest.raises(ValueError, match="inside"):
        _wall_qc_image(masks, artery)
