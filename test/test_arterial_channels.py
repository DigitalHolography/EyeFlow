"""Numerical references for the six beat-resolved, uncorrected vessel channels."""

import numpy as np
import pytest

from calculations.arterial_channels import compute_arterial_channels, compute_vessel_channels
from calculations.topology.arterial_masks import VesselMasks
from calculations.vessel_channel_variants import channel_waveforms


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
        rv_mask=rv, wall_mask=inner, background_mask=mask,
        cycle_boundaries=np.array([1, 3, 6]), dt_seconds=0.01,
    )


def test_power_means_precede_roots_and_ratios_in_native_coordinates():
    videos, options = _case()
    originals = [v.copy() for v in videos]
    result = compute_arterial_channels(*videos, **options)
    np.testing.assert_array_equal(result.t, np.arange(97) / 97)
    np.testing.assert_allclose(result.beat_duration_s, [0.02, 0.03])
    expected = {
        "sigma": np.sqrt(7.5), "sigma_bkg": 2, "sigma_W": np.sqrt(8.5),
        "R": 28 / 15, "R_bkg": 10 / 4, "R_W": 13 / 9,
    }
    assert set(result.per_beat) == set(expected)
    for name, value in expected.items():
        measurements = result.per_beat[name]
        assert measurements.shape == (97, 2, 2, 2)
        assert measurements.dtype == np.float32
        np.testing.assert_allclose(measurements[:, :, 0, 0], value)
        assert np.isnan(measurements[:, :, 0, 1]).all()  # absent segment
        assert np.isnan(measurements[:, :, 1, 0]).all() == name.endswith("_W")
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
    options["wall_mask"][0, 0] = np.array([11, 8])
    weights = _unit_weights(options["wall_mask"])
    baseline = compute_arterial_channels(*videos, **options)
    full = compute_arterial_channels(*videos, **options, wall_weights=weights)
    for name in baseline.per_beat:
        np.testing.assert_array_equal(full.per_beat[name], baseline.per_beat[name])

    weights[0, 0] = np.array([0.3, 1.0])
    result = compute_arterial_channels(*videos, **options, wall_weights=weights, chunk_frames=1)
    expected_sigma = np.sqrt((0.3 * 48 + 3) / (1.3 * 3))
    expected_ratio = (0.3 * 8 + 5) / (0.3 * 8 + 1)
    np.testing.assert_allclose(result.per_beat["sigma_W"][:, :, 0, 0], expected_sigma)
    np.testing.assert_allclose(result.per_beat["R_W"][:, :, 0, 0], expected_ratio)
    for name in ("R_W", "sigma_W"):
        assert np.isnan(result.per_beat[name][:, :, 0, 1]).all()
        np.testing.assert_array_equal(result.per_beat[name][:, :, 1], baseline.per_beat[name][:, :, 1])
    for name in ("sigma", "R", "sigma_bkg", "R_bkg"):
        np.testing.assert_array_equal(result.per_beat[name], baseline.per_beat[name])
    np.testing.assert_array_equal(result.t, baseline.t)
    np.testing.assert_array_equal(result.beat_duration_s, baseline.beat_duration_s)
    np.testing.assert_array_equal(weights[0, 0], [0.3, 1.0])
    np.testing.assert_array_equal(options["wall_mask"][0, 0], [11, 8])


@pytest.mark.parametrize("bad", [
    [0, 1], [-0.1, 1], [1.01, 1], [np.nan, 1], [np.inf, 1], [1j, 1], [True, False],
    [1], [[0.5, 1]], [],
])
def test_invalid_inner_coverage_rejected(bad):
    videos, options = _case()
    weights = _unit_weights(options["wall_mask"])
    weights[0, 0] = np.asarray(bad)
    with pytest.raises(ValueError, match="coverage weight"):
        compute_arterial_channels(*videos, **options, wall_weights=weights)


def test_weighted_inner_grid_requires_unique_pixels_within_lumen():
    videos, options = _case()
    weights = _unit_weights(options["wall_mask"])
    with pytest.raises(ValueError, match="mask grid"):
        compute_arterial_channels(*videos, **options, wall_weights=weights[:, :1])
    for indices, error in (([8, 8], "unique"), ([8, 20], "inside"), ([8, 35], "outside")):
        options["wall_mask"][0, 0] = np.array(indices)
        with pytest.raises(ValueError, match=error):
            compute_arterial_channels(*videos, **options, wall_weights=weights)


def test_unlabelled_arterial_rim_contributes_only_to_inner_powers():
    videos, options = _case()
    options["background_mask"].flat[12] = True
    artery = options["background_mask"].copy()
    baseline = compute_arterial_channels(*videos, **options)
    options["wall_mask"][0, 0] = np.array([12, 8])
    weights = _unit_weights(options["wall_mask"])
    weights[0, 0] = np.array([0.3, 1.0])
    with pytest.raises(ValueError, match="arterial segment"):
        compute_arterial_channels(*videos, **options, wall_weights=weights)

    result = compute_arterial_channels(*videos, **options, wall_weights=weights, artery_mask=artery)
    np.testing.assert_allclose(result.per_beat["sigma_W"][:, :, 0, 0], np.sqrt((0.3 * 12 + 3) / (1.3 * 3)))
    np.testing.assert_allclose(result.per_beat["R_W"][:, :, 0, 0], (0.3 * 10 + 5) / (0.3 * 4 + 1))
    for name in ("sigma", "R", "sigma_bkg", "R_bkg"):
        np.testing.assert_array_equal(result.per_beat[name], baseline.per_beat[name])


def test_full_artery_and_background_must_cover_both_lumen_and_inner_rim():
    videos, options = _case()
    options["wall_mask"][0, 0] = np.array([12, 8])
    options["background_mask"].flat[12] = True
    artery = options["background_mask"].copy()
    for malformed in (artery.T, artery.astype(np.uint8)):
        with pytest.raises(ValueError, match="Artery mask must be Boolean"):
            compute_arterial_channels(*videos, **options, artery_mask=malformed)
    for pixel in (9, 12):  # RV only, then W only
        missing = artery.copy()
        missing.flat[pixel] = False
        with pytest.raises(ValueError, match="inside the artery mask"):
            compute_arterial_channels(*videos, **options, artery_mask=missing)
        with pytest.raises(ValueError, match="Background interpolation mask"):
            compute_arterial_channels(*videos, **{**options, "background_mask": missing}, artery_mask=artery)


class _TracedVideo:
    def __init__(self, source, chunk):
        self.data, self.shape, self.dtype = source, source.shape, source.dtype
        self.chunk = chunk
        self.read = []

    def __getitem__(self, interval):
        assert isinstance(interval, slice)
        assert interval.stop - interval.start <= self.chunk
        self.read.extend(range(interval.start, interval.stop))
        return self.data[interval]


@pytest.mark.parametrize("chunk", [1, 2, 5, 8])
def test_unequal_beats_interpolate_powers_once_per_chunk_before_nonlinear_operations(chunk):
    videos, options = _case()
    frames = np.arange(7)
    for video, power in zip(videos, (1 + frames, 1e6 * (frames + 1)**2, 1 + frames, 2 * frames)):
        video[:] = power[:, None, None]

    lazy = [_TracedVideo(v, chunk) for v in videos]
    result = compute_arterial_channels(*lazy, **options, phase_count=6, chunk_frames=chunk)
    for video in lazy:
        assert video.read == list(range(1, 7))
    for beat, (first, last) in enumerate(((1, 3), (3, 6))):
        x = first + np.arange(6) * (last - first) / 6
        expected_sigma = np.sqrt(np.interp(x, frames, (frames + 1)**2) / (1 + x))
        for suffix in ("", "_bkg", "_W"):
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
    assert np.isfinite(result["sigma_W"][3, 0, 0, 0])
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


def _two_vessels():
    videos, options = _case()
    artery = np.zeros((5, 7), bool)
    vein = np.zeros_like(artery)
    artery.flat[8:12] = artery.flat[20] = True
    vein.flat[21:28] = vein.flat[29:31] = True

    def grid(shape, rv, left, right, coverage):
        arrays = [np.empty(shape, object) for _ in range(3)]
        for array, regions in zip(arrays, (rv, left, right)):
            for index, region in enumerate(regions):
                array.flat[index] = np.asarray(region, dtype=np.intp)
        return VesselMasks(*arrays, coverage, 2.)

    masks = {
        "artery": grid((1, 2), [[8, 9, 10, 11], [20]], [[8], []], [[11], []], artery.astype(float)),
        "vein": grid((2, 1), [[22, 23, 24, 25, 26], [29, 30]], [[21, 22], [29]], [[26, 27], []],
                     vein.astype(float)),
    }
    # Two unlabelled edge pixels and two half-weighted interior pixels.
    masks["vein"].wall_coverage.flat[[22, 26]] = 0.5
    videos[1][:, 3] = 3e6 * np.arange(1, 8)[:, None] * [9, 16, 25, 25, 25, 16, 9]
    videos[2][:, 3] = [1, 2, 4, 4, 4, 2, 1]
    videos[3][:, 3] = [9, 6, 12, 12, 12, 6, 9]
    return videos, masks, {"artery": artery, "vein": vein}, dict(
        cycle_boundaries=options["cycle_boundaries"], dt_seconds=options["dt_seconds"],
        background_mask=artery | vein, chunk_frames=2,
    )


@pytest.mark.parametrize("chunk", [1, 2, 5, 8])
def test_artery_and_vein_use_separate_grids_and_one_pass_on_the_same_beat_clock(monkeypatch, chunk):
    from calculations import arterial_channels

    videos, masks, vessels, options = _two_vessels()
    options.update(chunk_frames=chunk, cycle_boundaries=np.array([1, 3, 5]))
    expected = {
        name: compute_arterial_channels(
            *videos, rv_mask=grid.rv, wall_mask=grid.wall, wall_weights=grid.wall_weights,
            artery_mask=vessels[name], **options,
        )
        for name, grid in masks.items()
    }

    fills = 0
    interpolate = arterial_channels._interpolate_power

    def count_fills(frame, mask):
        nonlocal fills
        fills += 1
        return interpolate(frame, mask)

    monkeypatch.setattr(arterial_channels, "_interpolate_power", count_fills)
    sources = [_TracedVideo(v, options["chunk_frames"]) for v in videos]
    results = compute_vessel_channels(*sources, masks=masks, vessel_masks=vessels, **options)
    # Both incomplete tails are included, even with one-frame chunks.
    assert all(v.read == list(range(7)) for v in sources)
    assert fills == 3 * 7  # one M2, LF and HF fill per native frame
    for name in ("artery", "vein"):
        np.testing.assert_array_equal(results[name].t, expected[name].t)
        np.testing.assert_array_equal(results[name].beat_duration_s, expected[name].beat_duration_s)
        signals = results[name]
        for channel, values in expected[name].per_beat.items():
            np.testing.assert_array_equal(signals.per_beat[channel], values)
            assert signals.continuous[channel].shape == (7, *masks[name].rv.shape)
            assert signals.global_continuous[channel].shape == (7,)
            assert signals.global_per_beat[channel].shape == (97, 2)
            for raw in (signals.continuous, signals.global_continuous, signals.global_per_beat):
                assert raw[channel].dtype == np.float32
            np.testing.assert_array_equal(signals.continuous[channel][[1, 3]], values[0])
            np.testing.assert_array_equal(
                signals.global_continuous[channel][[1, 3]], signals.global_per_beat[channel][0],
            )

    # Only the first venous segment has bilateral support. Its time-varying
    # inner measurement must remain independent of arterial power.
    native = np.sqrt(np.arange(1, 8) * (9 * 2 + 16) / 3)
    np.testing.assert_allclose(results["vein"].continuous["sigma_W"][:, 0, 0], native)
    np.testing.assert_allclose(results["vein"].global_continuous["sigma_W"], native)
    np.testing.assert_allclose(results["artery"].global_continuous["sigma_W"], np.sqrt(8.5))
    vein = results["vein"].per_beat
    assert vein["sigma"].shape == (97, 2, 2, 1)
    # First beat starts at frame 1. Its M2 scale is twice the base value.
    np.testing.assert_allclose(vein["sigma"][0, 0, 0, 0], np.sqrt(2 * (16 * 2 + 25 * 3) / 5))
    np.testing.assert_allclose(vein["sigma_W"][0, 0, 0, 0], np.sqrt(2 * (9 * 2 + 16) / 3))
    np.testing.assert_allclose(vein["R"][:, :, 0, 0], 3.)
    np.testing.assert_allclose(vein["R_W"][:, :, 0, 0], 6.)
    np.testing.assert_allclose(vein["sigma_bkg"], 2.)
    np.testing.assert_allclose(vein["R_bkg"], 2.5)
    for key in ("sigma_W", "R_W"):
        assert np.isnan(vein[key][:, :, 1, 0]).all()  # unilateral segment
    assert np.isfinite(vein["sigma"][:, :, 1, 0]).all()


def test_vessel_grids_validate_ownership_and_exclude_unsampled_classes_from_background():
    videos, masks, vessels, options = _two_vessels()
    with pytest.raises(ValueError, match="native vessel mask"):
        compute_vessel_channels(*videos, masks=masks, vessel_masks={"artery": vessels["artery"]}, **options)
    with pytest.raises(ValueError, match="inside the vein mask"):
        compute_vessel_channels(*videos, masks={"vein": masks["artery"]}, vessel_masks=vessels, **options)
    only_vein = compute_vessel_channels(*videos, masks={"vein": masks["vein"]}, vessel_masks=vessels, **options)
    assert set(only_vein) == {"vein"}
    np.testing.assert_allclose(only_vein["vein"].per_beat["R_bkg"], 2.5)
    options["background_mask"] = vessels["vein"]
    with pytest.raises(ValueError, match="entire artery mask"):
        compute_vessel_channels(*videos, masks={"vein": masks["vein"]}, vessel_masks=vessels, **options)


def test_global_unions_count_overlapping_pixels_once_and_interpolate_powers_before_ratios():
    videos, masks, vessels, options = _two_vessels()
    grid = masks["artery"]
    grid.rv[0, 0] = np.array([8, 9, 10])
    grid.rv[0, 1] = np.array([9, 10, 11])
    grid.wall_right[0, 0] = grid.wall_left[0, 1] = np.array([10])
    grid.wall_right[0, 1] = np.array([11])
    grid.wall_coverage.flat[10] = .25
    # The unsampled arterial pixel at 20 must not enter the global reduction.
    videos[1][:, 2, 6] = 900e6
    videos[3][:, 2, 6] = 900
    for video, factor in zip(videos, (2, 4, 2, 3)):
        video[2] *= factor
    signals = compute_vessel_channels(
        *videos, masks=masks, vessel_masks=vessels, phase_count=4, **options,
    )["artery"]
    reference = {
        "sigma": np.sqrt((3 + 12 + 27 + 48) / (4 * 3)),
        "sigma_W": np.sqrt((3 + .25 * 27 + 48) / (2.25 * 3)),
        "sigma_bkg": 2.,
        "R": 28 / 15,
        "R_W": (5 + .25 * 11 + 8) / (1 + .25 * 4 + 8),
        "R_bkg": 10 / 4,
    }
    for key, base in reference.items():
        native = signals.global_continuous[key]
        np.testing.assert_allclose(native[[0, 1, 3, 4, 5, 6]], base)
        whole, halfway = (np.sqrt(4 / 2), np.sqrt(2.5 / 1.5)) if key.startswith("sigma") else (3 / 2, 2 / 1.5)
        np.testing.assert_allclose(native[2], base * whole)
        # Phase 1/4 is at frame 1.5, across a chunk boundary.
        expected = base * np.array([1., halfway, whole, halfway])
        np.testing.assert_allclose(signals.global_per_beat[key][:, 0], expected)
        np.testing.assert_allclose(signals.global_per_beat[key][:, 1], base)


def test_global_background_uses_unique_lumen_pixels_including_unilateral_segments():
    videos, masks, vessels, options = _two_vessels()
    masks["artery"].rv[0, 1] = np.array([8, 9, 20])  # overlaps [8, 9, 10, 11]
    y, x = np.indices(vessels["artery"].shape)
    videos[1][:] = (2 + x + y) * 1e6
    videos[2][:] = 4 + x
    videos[3][:] = 10 + y
    artery = compute_vessel_channels(*videos, masks=masks, vessel_masks=vessels, **options)["artery"]
    union = np.empty((1, 1), dtype=object)
    union[0, 0] = np.array([8, 9, 10, 11, 20])
    reference = compute_arterial_channels(*videos, rv_mask=union, wall_mask=union, **options)
    for channel in ("sigma_bkg", "R_bkg"):
        expected = reference.per_beat[channel][:, :, 0, 0]
        np.testing.assert_array_equal(artery.global_per_beat[channel], expected)
        np.testing.assert_allclose(artery.global_continuous[channel], expected[0, 0])


def test_global_missing_support_stays_local_to_the_affected_vessel_region_and_time():
    videos, masks, vessels, options = _two_vessels()
    masks["vein"].wall_right[0, 0] = np.empty(0, np.intp)
    videos[1][2, 1, 2] = np.nan  # artery only, outside its wall
    videos[2][0, 3] = 0  # first incomplete frame
    signals = compute_vessel_channels(*videos, masks=masks, vessel_masks=vessels, phase_count=4, **options)
    artery, vein = signals["artery"], signals["vein"]
    for key in ("sigma_W", "R_W"):
        assert np.isnan(vein.global_continuous[key]).all()
        assert np.isnan(vein.global_per_beat[key]).all()
        assert np.isfinite(artery.global_continuous[key]).all()
    assert np.isnan(vein.continuous["R"][0, 0, 0])
    assert np.isfinite(vein.global_continuous["R"][0])  # second segment still has positive LF
    assert np.isnan(artery.global_continuous["sigma"][2])
    np.testing.assert_array_equal(np.isnan(artery.global_per_beat["sigma"][:, 0]), [False, True, True, True])
    assert np.isfinite(artery.global_per_beat["sigma"][:, 1]).all()
    assert np.isfinite(vein.global_per_beat["sigma"]).all()
    assert np.isfinite(artery.global_per_beat["sigma_bkg"]).all()


def test_short_trace_and_exact_anchors_do_not_bridge_missing_samples():
    # A short native series passes through EyeFlow's Butterworth helper unchanged.
    native = np.arange(9, dtype=np.float32)
    native[1] = np.nan
    per_beat = np.array([[0, 4], [np.nan, 5], [2, 6], [3, 7]], dtype=np.float32)
    raw, filtered = channel_waveforms(
        native, per_beat, boundaries=np.array([0, 4, 8], dtype=np.uint64),
        missed=np.array([False, False]), dt_seconds=.01, cutoff_hz=15., harmonics=0,
    )
    np.testing.assert_array_equal(filtered.continuous, native)
    np.testing.assert_array_equal(filtered.per_beat, per_beat)
    for result in (raw, filtered):
        assert np.isnan(result.band_limited[:, 0]).all()
        np.testing.assert_allclose(result.band_limited[:, 1], 5.5)


def test_magnitude_reconstruction_uses_each_beat_and_keeps_raw_input_intact():
    # For 2 + cos(theta), the one-harmonic analytic signal is 2 + exp(i theta).
    angle = 2 * np.pi * np.arange(97) / 97
    per_beat = np.stack((2 + np.cos(angle), 5 + np.cos(angle)), axis=1).astype(np.float32)
    before = per_beat.copy()
    raw, filtered = channel_waveforms(
        np.full(101, 3, np.float32), per_beat, boundaries=np.array([0, 51, 100]),
        missed=np.array([False, True]), dt_seconds=.01, cutoff_hz=15., harmonics=1,
    )
    np.testing.assert_allclose(raw.band_limited[:, 0], np.sqrt(5 + 4 * np.cos(angle)), atol=1e-6)
    np.testing.assert_allclose(filtered.band_limited[:, 0], 3, atol=1e-6)
    for result in (raw, filtered):
        assert np.isnan(result.per_beat[:, 1]).all()
        assert np.isnan(result.band_limited[:, 1]).all()
    np.testing.assert_array_equal(per_beat, before)
