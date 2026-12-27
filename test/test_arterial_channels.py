"""Numerical references for the six beat-resolved, uncorrected arterial channels."""

import numpy as np
import pytest

from calculations.arterial_channels import compute_arterial_channels


def _case():
    shape = (7, 5, 7)
    rv = np.empty((2, 2), dtype=object)
    rv[0, 0], rv[0, 1], rv[1, 0], rv[1, 1] = map(np.array, ([8, 9, 10, 11], [], [20], [29, 30]))
    inner = rv.copy()
    inner[0, 0] = np.array([8, 11])
    inner[1, 0] = np.empty(0, dtype=np.intp)
    mask = np.zeros(shape[1:], bool)
    for indices in rv.flat:
        if indices.size:
            mask.flat[indices] = True
    videos = [np.full(shape, p, np.float32) for p in (2, 12e6, 4, 10)]
    videos[0][:, 0, 0] = 37  # M0 mean is 3 over the field, 2 inside the vessel.
    for video, powers in zip(videos[1:], ([3e6, 12e6, 27e6, 48e6], [1, 2, 4, 8], [5, 4, 11, 8])):
        video[:, 1, 1:5] = powers
    return videos, dict(
        rv_mask=rv, i_mask=inner, background_mask=mask,
        cycle_boundaries=np.array([1, 3, 6]), dt_seconds=0.01,
    )


def test_power_means_precede_roots_and_ratios_in_native_coordinates():
    videos, options = _case()
    originals = [v.copy() for v in videos]
    result = compute_arterial_channels(*videos, **options)
    np.testing.assert_array_equal(result.t, np.arange(97) / 97)
    np.testing.assert_allclose(result.beat_duration_s, [0.02, 0.03])
    expected = {
        "sigma": np.sqrt(7.5), "sigma_bkg": 2, "sigma_I": np.sqrt(8.5),
        "R": 28 / 15, "R_bkg": 10 / 4, "R_I": 13 / 9,
    }
    assert set(result.per_beat) == set(expected)
    for name, value in expected.items():
        measurements = result.per_beat[name]
        assert measurements.shape == (97, 2, 2, 2)
        assert measurements.dtype == np.float32
        np.testing.assert_allclose(measurements[:, :, 0, 0], value)
        assert np.isnan(measurements[:, :, 0, 1]).all()  # absent segment
        assert np.isnan(measurements[:, :, 1, 0]).all() == name.endswith("_I")
    for video, original in zip(videos, originals):
        np.testing.assert_array_equal(video, original)


def _unit_weights(inner):
    weights = np.empty_like(inner)
    for index, pixels in np.ndenumerate(inner):
        weights[index] = np.ones(pixels.size)
    return weights


def test_fractional_coverage_weights_only_inner_powers_before_roots_and_ratios():
    videos, options = _case()
    # Reverse the index order to ensure sorting does not detach weights from pixels.
    options["i_mask"][0, 0] = np.array([11, 8])
    weights = _unit_weights(options["i_mask"])
    baseline = compute_arterial_channels(*videos, **options)
    full = compute_arterial_channels(*videos, **options, i_weights=weights)
    for name in baseline.per_beat:
        np.testing.assert_array_equal(full.per_beat[name], baseline.per_beat[name])

    weights[0, 0] = np.array([0.3, 1.0])
    result = compute_arterial_channels(*videos, **options, i_weights=weights, chunk_frames=1)
    expected_sigma = np.sqrt((0.3 * 48 + 3) / (1.3 * 3))
    expected_ratio = (0.3 * 8 + 5) / (0.3 * 8 + 1)
    np.testing.assert_allclose(result.per_beat["sigma_I"][:, :, 0, 0], expected_sigma)
    np.testing.assert_allclose(result.per_beat["R_I"][:, :, 0, 0], expected_ratio)
    for name in ("R_I", "sigma_I"):
        assert np.isnan(result.per_beat[name][:, :, 0, 1]).all()
        np.testing.assert_array_equal(result.per_beat[name][:, :, 1], baseline.per_beat[name][:, :, 1])
    for name in ("sigma", "R", "sigma_bkg", "R_bkg"):
        np.testing.assert_array_equal(result.per_beat[name], baseline.per_beat[name])
    np.testing.assert_array_equal(result.t, baseline.t)
    np.testing.assert_array_equal(result.beat_duration_s, baseline.beat_duration_s)
    np.testing.assert_array_equal(weights[0, 0], [0.3, 1.0])
    np.testing.assert_array_equal(options["i_mask"][0, 0], [11, 8])


@pytest.mark.parametrize("bad", [
    [0, 1], [-0.1, 1], [1.01, 1], [np.nan, 1], [np.inf, 1], [1j, 1], [True, False],
    [1], [[0.5, 1]], [],
])
def test_invalid_inner_coverage_rejected(bad):
    videos, options = _case()
    weights = _unit_weights(options["i_mask"])
    weights[0, 0] = np.asarray(bad)
    with pytest.raises(ValueError, match="coverage weight"):
        compute_arterial_channels(*videos, **options, i_weights=weights)


def test_weighted_inner_grid_requires_unique_pixels_within_lumen():
    videos, options = _case()
    weights = _unit_weights(options["i_mask"])
    with pytest.raises(ValueError, match="mask grid"):
        compute_arterial_channels(*videos, **options, i_weights=weights[:, :1])
    for indices, error in (([8, 8], "unique"), ([8, 20], "inside"), ([8, 35], "outside")):
        options["i_mask"][0, 0] = np.array(indices)
        with pytest.raises(ValueError, match=error):
            compute_arterial_channels(*videos, **options, i_weights=weights)


def test_unlabelled_arterial_rim_contributes_only_to_inner_powers():
    videos, options = _case()
    options["background_mask"].flat[12] = True
    artery = options["background_mask"].copy()
    baseline = compute_arterial_channels(*videos, **options)
    options["i_mask"][0, 0] = np.array([12, 8])
    weights = _unit_weights(options["i_mask"])
    weights[0, 0] = np.array([0.3, 1.0])
    with pytest.raises(ValueError, match="arterial segment"):
        compute_arterial_channels(*videos, **options, i_weights=weights)

    result = compute_arterial_channels(*videos, **options, i_weights=weights, artery_mask=artery)
    np.testing.assert_allclose(result.per_beat["sigma_I"][:, :, 0, 0], np.sqrt((0.3 * 12 + 3) / (1.3 * 3)))
    np.testing.assert_allclose(result.per_beat["R_I"][:, :, 0, 0], (0.3 * 10 + 5) / (0.3 * 4 + 1))
    for name in ("sigma", "R", "sigma_bkg", "R_bkg"):
        np.testing.assert_array_equal(result.per_beat[name], baseline.per_beat[name])


def test_full_artery_and_background_must_cover_both_lumen_and_inner_rim():
    videos, options = _case()
    options["i_mask"][0, 0] = np.array([12, 8])
    options["background_mask"].flat[12] = True
    artery = options["background_mask"].copy()
    for malformed in (artery.T, artery.astype(np.uint8)):
        with pytest.raises(ValueError, match="Artery mask must be Boolean"):
            compute_arterial_channels(*videos, **options, artery_mask=malformed)
    for pixel in (9, 12):  # RV only, then I only
        missing = artery.copy()
        missing.flat[pixel] = False
        with pytest.raises(ValueError, match="inside the artery mask"):
            compute_arterial_channels(*videos, **options, artery_mask=missing)
        with pytest.raises(ValueError, match="Background interpolation mask"):
            compute_arterial_channels(*videos, **{**options, "background_mask": missing}, artery_mask=artery)


@pytest.mark.parametrize("chunk", [1, 2, 5, 8])
def test_unequal_beats_interpolate_powers_once_per_chunk_before_nonlinear_operations(chunk):
    videos, options = _case()
    frames = np.arange(7)
    for video, power in zip(videos, (1 + frames, 1e6 * (frames + 1)**2, 1 + frames, 2 * frames)):
        video[:] = power[:, None, None]

    class Lazy:
        def __init__(self, source):
            self.data, self.shape, self.dtype = source, source.shape, source.dtype
            self.read = []

        def __getitem__(self, interval):
            assert isinstance(interval, slice)
            assert interval.stop - interval.start <= chunk
            self.read.extend(range(interval.start, interval.stop))
            return self.data[interval]

    lazy = [Lazy(v) for v in videos]
    result = compute_arterial_channels(*lazy, **options, phase_count=6, chunk_frames=chunk)
    for video in lazy:
        assert video.read == list(range(1, 7))
    for beat, (first, last) in enumerate(((1, 3), (3, 6))):
        x = first + np.arange(6) * (last - first) / 6
        expected_sigma = np.sqrt(np.interp(x, frames, (frames + 1)**2) / (1 + x))
        for suffix in ("", "_bkg", "_I"):
            np.testing.assert_allclose(result.per_beat["sigma" + suffix][:, beat, 0, 0], expected_sigma)
            np.testing.assert_allclose(result.per_beat["R" + suffix][:, beat, 0, 0], 2 * x / (1 + x))


def test_background_fills_each_power_before_ratio_and_ignores_lumen_values():
    import cv2

    videos, options = _case()
    mask = options["background_mask"]
    y, x = np.indices(mask.shape)
    low, high = 10 + x + y, 15 + (x - 3)**2 + y
    means = []
    for frame, video in zip((low, high), videos[2:]):
        video[:] = frame
        video[:, mask] = 1e8
        scale = 1000 / frame[~mask].max()
        working = np.where(mask, 0, frame * scale).astype(np.float32)
        filled = cv2.inpaint(working, mask.astype(np.uint8), 5, cv2.INPAINT_TELEA) / scale
        means.append(filled[1, 1:5].mean())
    result = compute_arterial_channels(*videos, **options)
    np.testing.assert_allclose(result.per_beat["R_bkg"][:, :, 0, 0], means[1] / means[0], rtol=2e-6)
    np.testing.assert_allclose(result.per_beat["R"][:, :, 0, 0], 1)


def test_missing_support_invalid_denominators_and_exact_anchor_isolation():
    videos, options = _case()
    videos[0][1] = 0
    videos[1][2, 1, 2] = np.nan
    videos[2][3, 1, 1:5] = 0
    videos[3][4] = -1
    options["background_mask"][:] = True
    result = compute_arterial_channels(*videos, **options, phase_count=6, chunk_frames=1).per_beat
    for name in ("R_bkg", "sigma_bkg"):
        assert np.isnan(result[name]).all()
    assert np.isnan(result["sigma"][0, 0]).all()
    assert np.isnan(result["sigma"][3, 0, 0, 0])
    assert np.isfinite(result["sigma_I"][3, 0, 0, 0])
    assert np.isfinite(result["sigma"][0, 1, 0, 0])
    assert np.isnan(result["R"][0, 1, 0, 0])
    assert np.isnan(result["R"][2, 1, 0, 0])
    assert np.isfinite(result["R"][4, 1, 0, 0])


@pytest.mark.parametrize("bad", [
    {"cycle_boundaries": [1, 3, 3]}, {"cycle_boundaries": [0, 7]},
    {"cycle_boundaries": [1.5, 4.5]}, {"dt_seconds": -1}, {"dt_seconds": np.nan},
    {"phase_count": 1}, {"chunk_frames": 0}, {"background_mask": np.zeros((5, 7), bool)},
])
def test_inconsistent_coordinates_are_rejected(bad):
    videos, options = _case()
    with pytest.raises(ValueError):
        compute_arterial_channels(*videos, **{**options, **bad})
