"""Frequency-band quantitative velocity estimation contracts."""

from __future__ import annotations

import json
import tempfile
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import h5py
import numpy as np
import pytest
from scipy import ndimage as ndi

from app_settings import UserSettings
from input_output.schema import (
    EyeFlowOutputPaths,
    HolodopplerSource,
    ImageMaps,
)
from pipeline_engine.context import RawH5SourceReader
from pipelines.velocity.estimation import (
    DEFAULT_LASER_WAVELENGTH_METERS,
    DEFAULT_NUMERICAL_APERTURE,
    FrequencyBandsEstimatorInputs,
    _build_velocity_provenance,
    _doppler_frequency_to_velocity_mm_s,
    _prepare_velocity_workflow,
    estimate_retinal_velocity,
    iter_velocity_estimator_chunks,
    resolve_velocity_estimator_inputs,
)
from pipelines.velocity.outputs import pack_velocity_outputs
from pipelines.velocity.semantics import resolve_velocity_semantics
from pipelines.velocity_analysis.outputs.continuous import (
    pack_continuous_velocity_outputs,
)

LF_PATH = "band_0_3000_9000"
HF_PATH = "band_1_9000_18000"


def test_frequency_band_chunks_handle_nonpositive_samples_without_mutating_inputs(monkeypatch):
    monkeypatch.setattr("pipelines.velocity.estimation.SCRATCH_FRAME_CHUNK_SIZE", 2)
    high = np.tile(np.array([[[-4, -2, 6], [2, 0, 4]]], dtype=np.float32), (3, 1, 1))
    low = np.tile(np.array([[[2, 0, 0], [1, 0, 2]]], dtype=np.float32), (3, 1, 1))
    low[2, 1, 2] = -2
    original_high, original_low = high.copy(), low.copy()
    with UserSettings(values={"band_ratio_frequency_scale_hz": 3.0}).activate():
        inputs = resolve_velocity_estimator_inputs(
            ImageMaps(moment0=None, moment2=None, band_lf=low, band_hf=high),
            velocity_estimation_method="frequency_bands",
        )
    with (
        np.errstate(divide="raise", invalid="raise"),
        patch("pipelines.velocity.estimation.Logger.log_warning") as warning,
    ):
        chunks = list(iter_velocity_estimator_chunks(
            inputs, vessel_mask=np.zeros((2, 3), dtype=bool),
            neighborhood_mask=np.ones((2, 3), dtype=bool),
        ))

    expected = np.tile(np.array([[[0, 0, 0], [6, 0, 6]]], dtype=np.float32), (3, 1, 1))
    expected[2, 1, 2] = 0
    frequency = np.concatenate([chunk.rms_frequency for chunk in chunks])
    np.testing.assert_array_equal(frequency, expected)
    assert frequency.dtype == np.float32
    np.testing.assert_array_equal(
        np.concatenate([chunk.background_image for chunk in chunks]), np.maximum(original_low, 0),
    )
    assert any(
        f"/{LF_PATH}" in call.args[0] and "frames 2:3" in call.args[0]
        for call in warning.call_args_list
    )
    np.testing.assert_array_equal(high, original_high)
    np.testing.assert_array_equal(low, original_low)


def test_moment_chunks_floor_each_spatial_mean_at_single_precision_epsilon() -> None:
    epsilon = np.finfo(np.float32).eps
    means = np.array([-epsilon, 0, epsilon / 2, epsilon, 2 * epsilon, 1, np.nan], dtype=np.float32)
    # Spatially nonuniform M0 checks normalization by the frame mean, rather
    # than by individual pixels. A NaN mean must still propagate to its frame.
    moment0 = means[:, None, None] * np.array([[0, 0, 0], [2, 2, 2]], dtype=np.float32)
    moment2 = np.broadcast_to(
        epsilon * np.array([[0, 1, 4], [9, 16, 25]], dtype=np.float32), moment0.shape,
    ).copy()
    original_m0, original_m2 = moment0.copy(), moment2.copy()
    inputs = resolve_velocity_estimator_inputs(
        ImageMaps(moment0=moment0, moment2=moment2), velocity_estimation_method="doppler_moments",
    )
    with (
        patch("pipelines.velocity.estimation.SCRATCH_FRAME_CHUNK_SIZE", 2),
        np.errstate(divide="raise", invalid="raise"),
    ):
        chunks = list(iter_velocity_estimator_chunks(
            inputs, vessel_mask=np.zeros((2, 3), dtype=bool),
            neighborhood_mask=np.ones((2, 3), dtype=bool),
        ))
    denominators = np.array(
        [epsilon, epsilon, epsilon, epsilon, 2 * epsilon, 1, np.nan], dtype=np.float32,
    )
    expected = np.sqrt(moment2 / denominators[:, None, None])
    actual = np.concatenate([chunk.rms_frequency for chunk in chunks])
    np.testing.assert_allclose(actual, expected, rtol=1e-6, equal_nan=True)
    assert actual.dtype == np.float32
    np.testing.assert_array_equal(
        np.concatenate([chunk.background_image for chunk in chunks]), original_m0,
    )
    np.testing.assert_array_equal(moment0, original_m0)
    np.testing.assert_array_equal(moment2, original_m2)


def test_frequency_band_estimator_converts_ratio_frequency_to_mm_per_second(monkeypatch) -> None:
    monkeypatch.setattr("pipelines.velocity.estimation.SCRATCH_FRAME_CHUNK_SIZE", 1)
    shape = (2, 16, 16)
    low = np.ones(shape, dtype=np.float32)
    artery = np.zeros(shape[1:], dtype=bool)
    vein = np.zeros(shape[1:], dtype=bool)
    artery[6:11, 8:13] = True
    vein[9:14, 2:7] = True
    artery[4, 11] = True
    background_exclusion = artery | vein
    background_exclusion[1:6, 1:6] = True
    # Sample a measured vessel, background-only vessel support, and the unmasked neighborhood.
    low[:, 8, 10] = 1e-8
    low[:, 3, 3] = 0.0
    low[:, 3, 4] = 1e-8
    low[:, 15, 0] = 0.0
    low[:, 15, 15] = 1e-8
    high = low.copy()
    high[:, [8, 11, 4], [10, 4, 11]] *= 4.0

    options = dict(
        image_maps=ImageMaps(
            moment0=None,
            moment2=None,
            band_lf=low,
            band_hf=high,
        ),
        velocity_estimation_method="frequency_bands",
        artery_mask=artery,
        vein_mask=vein,
        background_mask=background_exclusion,
        optic_disc_center=(7.5, 7.5),
    )
    with UserSettings(values={"band_ratio_frequency_scale_hz": 2.0}).activate():
        result = estimate_retinal_velocity(**options)
    with UserSettings(values={"band_ratio_frequency_scale_hz": 0.002}).activate():
        sub_hz = estimate_retinal_velocity(**options)
    velocity = np.asarray(result.maps.velocity)
    reconstructed = result.maps.background_reconstruction_mask
    expected_reconstruction = ndi.distance_transform_edt(~background_exclusion) <= 2
    np.testing.assert_array_equal(reconstructed, expected_reconstruction)
    np.testing.assert_array_equal(
        result.maps.frms_background_average[~reconstructed],
        result.maps.frms_average[~reconstructed],
    )
    np.testing.assert_array_equal(velocity[:, ~reconstructed], 0.0)
    np.testing.assert_allclose(
        sub_hz.maps.frms_background_average * 1000,
        result.maps.frms_background_average,
        atol=0.02,
    )

    sampled_vessels = np.zeros(shape[1:], dtype=bool)
    sampled_vessels[[8, 11], [10, 4]] = True
    background_hz = result.maps.frms_background_average[sampled_vessels].astype(np.float64)
    assert np.all(background_hz < 8.0)
    expected_delta_hz = np.sqrt(8.0**2 - background_hz**2)
    expected = 8e3 * DEFAULT_LASER_WAVELENGTH_METERS * expected_delta_hz
    np.testing.assert_allclose(
        velocity[:, sampled_vessels], np.broadcast_to(expected, (shape[0], expected.size)), rtol=1e-5,
    )
    np.testing.assert_allclose(
        result.maps.velocity_average_masked,
        np.mean(velocity, axis=0),
        rtol=1e-5,
    )
    np.testing.assert_array_equal(result.maps.moment0_average, low[0])
    np.testing.assert_allclose(result.maps.frms_average[sampled_vessels], 8.0)
    assert result.provenance["velocity_estimation_method"] == "frequency_bands"
    assert result.provenance["velocity_quantity"] == "physical_velocity"
    assert result.provenance["velocity_unit"] == "mm/s"
    assert result.provenance["band_ratio_frequency_scale_hz"] == 2.0
    assert result.provenance["band_lf_source_path"] == f"/{LF_PATH}"
    assert result.provenance["band_hf_source_path"] == f"/{HF_PATH}"
    assert result.provenance["band_hf_negative_value_policy"] == "clamp_to_zero_before_ratio"
    assert result.provenance["band_lf_negative_value_policy"] == "clamp_to_zero_before_ratio"
    assert result.provenance["band_lf_zero_value_policy"] == "zero_ratio_without_division"
    assert result.provenance["band_lf_zero_sample_count"] == 4
    assert result.provenance["band_lf_near_zero_sample_count"] == 6
    assert result.provenance["band_lf_vessel_zero_sample_count"] == 0
    assert result.provenance["band_lf_vessel_near_zero_sample_count"] == 2
    assert result.provenance["band_lf_neighborhood_zero_sample_count"] == 2
    assert result.provenance["band_lf_neighborhood_near_zero_sample_count"] == 2
    assert result.provenance["velocity_inpainting_method"] == "telea"
    assert result.provenance["velocity_inpainting_radius"] == 5
    assert result.provenance["velocity_background_mask_operation"] == "dilation"
    assert result.provenance["velocity_background_mask_radius_px"] == 2
    assert "velocity_background_mask_dilation_radius_px" not in result.provenance


def test_band_mask_dilates_vessel_support_at_image_edges() -> None:
    low = np.ones((1, 16, 16), dtype=np.float32)
    high = low.copy()
    artery = np.zeros(low.shape[1:], dtype=bool)
    artery[:, 7:13] = True
    high[:, artery] = 4.0
    high[:, 8, 5] = 3.0
    options = dict(
        image_maps=ImageMaps(moment0=low, moment2=high**2, band_lf=low, band_hf=high),
        artery_mask=artery,
        vein_mask=np.zeros_like(artery),
        optic_disc_center=(7.5, 7.5),
    )
    moments = estimate_retinal_velocity(**options, velocity_estimation_method="doppler_moments")
    bands = estimate_retinal_velocity(**options, velocity_estimation_method="frequency_bands")

    expected = np.zeros_like(artery)
    expected[:, 5:15] = True
    np.testing.assert_array_equal(moments.maps.background_reconstruction_mask, expected)
    np.testing.assert_array_equal(bands.maps.background_reconstruction_mask, expected)
    assert np.all(bands.maps.velocity[:, artery] > 0)
    assert bands.maps.velocity[0, 8, 5] > 0
    np.testing.assert_array_equal(bands.maps.velocity[:, ~expected], 0.0)


def test_band_only_workflow_correction_reaches_velocity_outputs() -> None:
    shape = (2, 16, 16)
    low = np.ones(shape, dtype=np.float32)
    high = low.copy()
    artery = np.zeros(shape[1:], dtype=bool)
    artery[8, 10] = True
    high[:, 8, 10] = [4.0, 0.0]
    kwargs = {
        "image_maps": ImageMaps(moment0=low, moment2=high**2, band_lf=low, band_hf=high),
        "artery_mask": artery,
        "vein_mask": np.zeros_like(artery),
        "optic_disc_center": (7.5, 7.5),
        "local_background_dist": 0,
    }
    prepare_band_workflow = _prepare_velocity_workflow.dispatch(FrequencyBandsEstimatorInputs)

    def prepare_linear_band_workflow(inputs, **options):
        workflow = prepare_band_workflow(inputs, **options)
        return replace(
            workflow,
            remove_background=np.subtract,
            correction_provenance={
                **workflow.correction_provenance,
                "velocity_background_removal": "linear_subtraction",
            },
        )

    _prepare_velocity_workflow.register(
        FrequencyBandsEstimatorInputs, prepare_linear_band_workflow,
    )
    try:
        bands = estimate_retinal_velocity(velocity_estimation_method="frequency_bands", **kwargs)
        moments = estimate_retinal_velocity(velocity_estimation_method="doppler_moments", **kwargs)
    finally:
        _prepare_velocity_workflow.register(FrequencyBandsEstimatorInputs, prepare_band_workflow)

    band_delta = np.array([3.0, -1.0], dtype=np.float32)
    expected_velocity = _doppler_frequency_to_velocity_mm_s(band_delta)
    np.testing.assert_allclose(
        bands.maps.delta_frms_average[artery], [band_delta.mean()], rtol=1e-6,
    )
    np.testing.assert_allclose(bands.maps.velocity[:, 8, 10], expected_velocity, rtol=1e-6)
    np.testing.assert_allclose(bands.artery.delta_frms, band_delta, rtol=1e-6)
    np.testing.assert_allclose(bands.artery.velocity, expected_velocity, rtol=1e-6)
    assert bands.provenance["velocity_background_removal"] == "linear_subtraction"
    np.testing.assert_allclose(moments.artery.delta_frms, [np.sqrt(15.0), -1.0])
    assert moments.provenance["velocity_inpainting_method"] == "telea"
    assert "velocity_background_removal" not in moments.provenance


def test_frequency_band_estimator_rejects_nonfinite_lf() -> None:
    low = np.ones((1, 8, 8), dtype=np.float32)
    high = np.ones_like(low)
    low[0, 0, 0] = np.inf
    mask = np.zeros((8, 8), dtype=bool)

    with pytest.raises(ValueError, match="non-finite values"):
        estimate_retinal_velocity(
            image_maps=ImageMaps(
                moment0=None,
                moment2=None,
                band_lf=low,
                band_hf=high,
            ),
            velocity_estimation_method="frequency_bands",
            artery_mask=mask,
            vein_mask=mask,
            optic_disc_center=(3.5, 3.5),
            local_background_dist=1,
            retain_velocity_video=False,
        )


@pytest.mark.parametrize("available_paths", [(), (LF_PATH,)])
def test_frequency_band_source_requires_two_matching_videos(available_paths, tmp_path) -> None:
    hd_path = tmp_path / "missing_bands_HD.h5"
    with h5py.File(hd_path, "w") as hd:
        for path in available_paths:
            hd.create_dataset(path, data=np.ones((1, 2, 2), dtype=np.float32))
        hd.create_dataset("band_1_other", data=np.ones((1, 2, 2)))
        hd.create_group("band_9_1_2")
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        with pytest.raises(KeyError) as error:
            source.frequency_bands()

    message = str(error.value)
    assert "frequency_bands" in message
    assert "at least two" in message
    assert "band_<i>_<n>_<m>" in message
    assert f"found {len(available_paths)}" in message
    assert "missing_bands_HD.h5" in message


@pytest.mark.parametrize("declared", [False, True])
@pytest.mark.parametrize("middle", [False, True])
def test_band_roles_resolve_fractional_bounds_and_ignore_projections(tmp_path, declared, middle):
    low, high = "band_7_3000.0_6000.5", "band_1_9e3_18000"
    with h5py.File(tmp_path / "bands.h5", "w") as hd:
        if declared:
            hd["HD_parameters"] = json.dumps({"band_roles": {"low": low, "high": high}})
        hd[high] = np.full((2, 3, 4), 2)
        hd[low] = np.full((2, 3, 4), 1)
        if middle:
            hd["band_4_6000.5_9000"] = np.full((2, 3, 4), 3)
        hd["band_0_0_1"] = np.ones((3, 4))
        hd["band_10_18000_30000_mean"] = np.ones((2, 3, 4))
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        assert [node.name for node in source.frequency_bands()] == ["/" + low, "/" + high]


@pytest.mark.parametrize("roles,exception", [
    ({"low": LF_PATH, "high": "band_2_18000_30000"}, KeyError),
    ({"low": HF_PATH, "high": LF_PATH}, ValueError),
    ({"low": LF_PATH, "high": LF_PATH}, ValueError),
    ({"low": LF_PATH}, ValueError),
    ({"low": LF_PATH, "high": HF_PATH + "_mean"}, ValueError),
])
def test_invalid_band_roles_never_substitute_other_videos_or_block_moments(tmp_path, roles, exception):
    with h5py.File(tmp_path / "selective.h5", "w") as hd:
        hd["HD_parameters"] = json.dumps({"band_roles": roles})
        for path in (LF_PATH, HF_PATH, "moment0"):
            hd[path] = np.ones((1, 2, 3))
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        assert source.moment0(required=True).shape == (1, 2, 3)
        with pytest.raises(exception):
            source.frequency_bands()


def test_duplicate_legacy_extremes_require_declared_roles(tmp_path):
    with h5py.File(tmp_path / "ambiguous.h5", "w") as hd:
        for path in (LF_PATH, HF_PATH, "band_2_3000_9000"):
            hd[path] = np.ones((1, 2, 3))
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        with pytest.raises(ValueError, match="Ambiguous"):
            source.frequency_bands()
        hd["HD_parameters"] = json.dumps({"band_roles": {"low": LF_PATH, "high": HF_PATH}})
        assert source.frequency_bands()[0].name == "/" + LF_PATH


@pytest.mark.parametrize(
    ("paths", "expected_low", "expected_high"),
    [
        (("band_0_100_200", "band_8_20_80", "band_4_9_15"),
         "band_4_9_15", "band_0_100_200"),
        (("band_0_10_100", "band_7_10_20", "band_3_10_90"),
         "band_7_10_20", "band_0_10_100"),
    ],
)
def test_frequency_band_source_sorts_numeric_ranges_and_preserves_provenance(
    paths, expected_low, expected_high, tmp_path,
) -> None:
    with h5py.File(tmp_path / "bands.h5", "w") as hd:
        for path in paths:
            hd.create_dataset(path, data=np.ones((1, 2, 2), dtype=np.float32))
        for path in ("band_2_0_999_extra", "prefix_band_2_0_999", "band_0_999", "band_x_0_999"):
            hd.create_dataset(path, data=np.zeros((1, 2, 2)))
        hd.create_group("band_99_0_999")
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        low, high = source.frequency_bands()
        assert isinstance(low, h5py.Dataset)
        assert isinstance(high, h5py.Dataset)
        assert low.name == f"/{expected_low}"
        assert high.name == f"/{expected_high}"
        inputs = resolve_velocity_estimator_inputs(
            ImageMaps(moment0=None, moment2=None, band_lf=low, band_hf=high),
            velocity_estimation_method="frequency_bands",
        )
        provenance = _build_velocity_provenance(
            inputs, diagnostic_counts={},
            laser_wavelength_m=DEFAULT_LASER_WAVELENGTH_METERS,
            numerical_aperture=DEFAULT_NUMERICAL_APERTURE,
        )
        assert provenance["band_lf_source_path"] == low.name
        assert provenance["band_hf_source_path"] == high.name


@pytest.mark.parametrize(
    ("low", "high", "error_type", "message"),
    [
        (
            np.ones((2, 2), dtype=np.float32),
            np.ones((2, 2, 2), dtype=np.float32),
            ValueError,
            "3-D",
        ),
        (
            np.full((1, 2, 2), b"x", dtype="S1"),
            np.ones((1, 2, 2), dtype=np.float32),
            TypeError,
            "numeric",
        ),
        (
            np.ones((1, 2, 2), dtype=np.float32),
            np.ones((2, 2, 2), dtype=np.float32),
            ValueError,
            "identical",
        ),
    ],
)
def test_frequency_band_source_validates_rank_dtype_and_shape(
    low: np.ndarray,
    high: np.ndarray,
    error_type: type[Exception],
    message: str,
) -> None:
    with tempfile.TemporaryDirectory() as tmp_dir:
        hd_path = Path(tmp_dir) / "invalid_bands_HD.h5"
        with h5py.File(hd_path, "w") as hd:
            hd.create_dataset(LF_PATH, data=low)
            hd.create_dataset(HF_PATH, data=high)
        with h5py.File(hd_path, "r") as hd:
            source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
            with pytest.raises(error_type, match=message):
                source.frequency_bands()


def test_frequency_band_output_units_and_human_label_are_physical() -> None:
    schema = EyeFlowOutputPaths.active()
    values = np.asarray([1.0, 2.0], dtype=np.float32)
    provenance = {
        "velocity_estimation_method": "frequency_bands",
        "velocity_quantity": "physical_velocity",
        "velocity_unit": "mm/s",
        "band_ratio_frequency_scale_hz": 1.0,
        "band_ratio_calibration_model": "linear_origin",
        "band_ratio_calibration_source": "eyeflow_setting",
        "band_ratio_calibration_version": "1",
        "laser_wavelength_m": 8.52e-7,
        "numerical_aperture": 0.124,
    }
    analysis = SimpleNamespace(
        provenance=provenance,
        dt_seconds=0.01,
        continuous=lambda _vessel, raw=False: values,
    )

    outputs = pack_continuous_velocity_outputs(analysis)
    semantics = resolve_velocity_semantics(analysis)

    assert outputs[schema.analysis.retinal_artery_velocity_signal][1]["unit"] == "mm/s"
    assert outputs[schema.analysis.retinal_vein_velocity_signal][1]["unit"] == "mm/s"
    assert (
        outputs[schema.analysis.retinal_artery_velocity_signal][1]["band_ratio_frequency_scale_hz"]
        == 1.0
    )
    assert semantics.axis_label == "Velocity (mm/s)"


def test_frequency_maps_are_persisted_in_hz_with_calibration_provenance() -> None:
    schema = EyeFlowOutputPaths.active()
    provenance = {
        "velocity_estimation_method": "frequency_bands",
        "velocity_quantity": "physical_velocity",
        "velocity_unit": "mm/s",
        "band_ratio_frequency_scale_hz": 2.0,
        "band_ratio_calibration_model": "linear_origin",
        "band_ratio_calibration_source": "eyeflow_setting",
        "band_ratio_calibration_version": "1",
        "laser_wavelength_m": 8.52e-7,
        "numerical_aperture": 0.124,
    }
    spectral = SimpleNamespace(
        fundamental_hz=1.0,
        heart_rate_bpm=60.0,
        heart_rate_ste_bpm=0.0,
        period_seconds=1.0,
    )
    analysis = SimpleNamespace(
        provenance=provenance,
        maps=SimpleNamespace(
            velocity_average_masked=np.asarray(
                [[7.0, 8.0, 9.0], [10.0, 11.0, 12.0]],
                dtype=np.float32,
            ),
            frms_average=np.asarray(
                [[13.0, 14.0, 15.0], [16.0, 17.0, 18.0]],
                dtype=np.float32,
            ),
            frms_background_average=np.asarray(
                [[19.0, 20.0, 21.0], [22.0, 23.0, 24.0]],
                dtype=np.float32,
            ),
            delta_frms_average=np.zeros((2, 3), dtype=np.float32),
        ),
        cardiac_cycle=SimpleNamespace(spectral=spectral),
        cycle_boundary_indexes=np.asarray([0, 1], dtype=np.int32),
        cycle_durations_seconds=np.asarray([1.0], dtype=np.float32),
    )

    outputs = pack_velocity_outputs(analysis)
    attrs = outputs[schema.analysis.fRMS_avg][1]

    np.testing.assert_array_equal(
        outputs[schema.analysis.velocity_map_avg_masked][0],
        np.asarray(
            [[10.0, 7.0], [11.0, 8.0], [12.0, 9.0]],
            dtype=np.float32,
        ),
    )
    np.testing.assert_array_equal(
        outputs[schema.analysis.fRMS_avg][0],
        np.asarray(
            [[16.0, 13.0], [17.0, 14.0], [18.0, 15.0]],
            dtype=np.float32,
        ),
    )
    np.testing.assert_array_equal(
        outputs[schema.analysis.fRMS_bkg_avg][0],
        np.asarray(
            [[22.0, 19.0], [23.0, 20.0], [24.0, 21.0]],
            dtype=np.float32,
        ),
    )
    assert attrs["unit"] == "Hz"
    assert attrs["quantity"] == "rms_frequency"
    assert attrs["velocity_estimation_method"] == "frequency_bands"
    assert attrs["band_ratio_frequency_scale_hz"] == 2.0
    assert attrs["dimDesc"] == ["x", "y"]
    assert attrs["coordinate_system"] == "image_pixel"
    assert attrs["image_origin"] == "lower_left"
    assert attrs["y_axis_direction"] == "increasing_toward_north"


def test_dimensionless_velocity_metadata_is_rejected() -> None:
    with pytest.raises(ValueError, match="physical_velocity"):
        resolve_velocity_semantics(
            {
                "velocity_estimation_method": "frequency_bands",
                "velocity_quantity": "relative_velocity_index",
                "velocity_unit": "1",
            }
        )


@pytest.mark.parametrize("names", [
    ("LF_M0", "HF_M0", LF_PATH, HF_PATH),
    ("band_3000_6000", "band_9000_18000"),
    (LF_PATH, HF_PATH, "band_0_999", "band_30000_40000"),
])
def test_legacy_pair_naming_schemes_are_never_mixed(tmp_path, names) -> None:
    with h5py.File(tmp_path / "legacy.h5", "w") as hd:
        for name in names:
            hd[name] = np.ones((1, 2, 2))
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        assert [node.name for node in source.frequency_bands()] == ["/" + name for name in names[:2]]


def test_incomplete_legacy_alias_cannot_use_unrelated_pair(tmp_path) -> None:
    with h5py.File(tmp_path / "legacy.h5", "w") as hd:
        for name in ("LF_M0", LF_PATH, HF_PATH):
            hd[name] = np.ones((1, 2, 2))
        source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
        with pytest.raises(KeyError):
            source.frequency_bands()
