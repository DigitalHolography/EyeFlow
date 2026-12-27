"""Geometry checks for two-sided retinal vessel references on native HD frames."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from calculations.topology import OpticDisc, segment_mask_areas_pixels
from calculations.topology.arterial_masks import build_arterial_masks, build_vessel_masks
from calculations.vessel_segments.sampling import prepare_sampling_plan


def _topology(
    labels: np.ndarray,
    annuli: np.ndarray | None = None,
    branch_ids: tuple[int, ...] = (1,),
) -> SimpleNamespace:
    if annuli is None:
        annuli = np.ones((1, *labels.shape), dtype=bool)
    return SimpleNamespace(
        labels=labels, annulus_masks=annuli, branch_ids=np.asarray(branch_ids, dtype=np.int32),
    )


def test_whole_artery_erosion_excludes_branch_ring_and_vessel_end_caps() -> None:
    y, x = np.indices((19, 34))
    artery = (y >= 5) & (y < 14) & (x >= 2) & (x < 32)
    # A branch boundary and two overlapping radial sections traverse one artery.
    labels = np.where(artery, np.where(x < 15, 7, 3), 0)
    annuli = np.stack([x < 17, (x >= 13) & (x < 21), x >= 23])
    topology = _topology(labels, annuli, branch_ids=(3, 7))
    artery.setflags(write=False)
    masks = build_arterial_masks(topology, artery, np.full((3, 2), 90.0))
    assert masks.rv.shape == (2, 3)
    for k, branch in enumerate((3, 7)):
        for r, annulus in enumerate(annuli):
            segment = (labels == branch) & annulus
            # At the two physical ends a transverse line has no eroded core.
            interior_x = (x >= 4) & (x < 30)
            left = segment & interior_x & (y < 7)
            right = segment & interior_x & (y >= 12)
            np.testing.assert_array_equal(masks.rv[k, r], np.flatnonzero(segment))
            np.testing.assert_array_equal(masks.wall_left[k, r], np.flatnonzero(left))
            np.testing.assert_array_equal(masks.wall_right[k, r], np.flatnonzero(right))
            np.testing.assert_array_equal(masks.wall[k, r], np.flatnonzero(left | right))
    assert masks.rv[1, 2].size == 0
    assert np.intersect1d(masks.wall[1, 0], masks.wall[1, 1]).size == 8


@pytest.mark.parametrize(("radius", "coverage"), [
    (1.3, [0, 0, 0, .27, .99, 1]),
    (2.0, [0, 0, .32, .96, 1, 1]),
])
def test_oblique_artery_reverses_sides_without_changing_bilateral_support(
    radius: float, coverage: list[float],
) -> None:
    y, x = np.indices((28, 38))
    artery = np.abs(y - x) <= 5
    annulus = ((x >= 8) & (x <= 19))[None]
    topology = _topology(artery.astype(int), annulus)
    forward = build_arterial_masks(topology, artery, np.array([[135.]]), radius_px=radius)
    reverse = build_arterial_masks(topology, artery, np.array([[-45.]]), radius_px=radius)
    # For |x-y| = 0…5, count the 10×10 sample centers within the given
    # distance of the nearest background square on |x-y| = 6.
    segment = artery & annulus[0]
    weights = np.asarray(coverage)[np.abs(x - y)[segment]]
    np.testing.assert_allclose(forward.wall_coverage[segment], weights)
    np.testing.assert_allclose(forward.wall_weights[0, 0], weights[weights > 0])
    first_layer = np.flatnonzero(coverage)[0]
    expected_left = np.flatnonzero(segment & (x - y >= first_layer))
    expected_right = np.flatnonzero(segment & (y - x >= first_layer))
    np.testing.assert_array_equal(forward.wall_left[0, 0], expected_left)
    np.testing.assert_array_equal(forward.wall_right[0, 0], expected_right)
    np.testing.assert_array_equal(reverse.wall_left[0, 0], expected_right)
    np.testing.assert_array_equal(reverse.wall_right[0, 0], expected_left)
    np.testing.assert_array_equal(forward.wall[0, 0], reverse.wall[0, 0])
    np.testing.assert_array_equal(forward.wall_weights[0, 0], reverse.wall_weights[0, 0])


def test_frame_edge_never_counts_as_an_observed_wall() -> None:
    y, x = np.indices((17, 26))
    artery = x < 9
    topology = _topology(artery.astype(int), ((y >= 4) & (y < 12))[None])
    masks = build_arterial_masks(topology, artery, np.zeros((1, 1)))
    assert masks.wall_left[0, 0].size == 0
    assert masks.wall_right[0, 0].size == 16
    assert masks.wall[0, 0].size == 0
    assert masks.rv[0, 0].size == 72


@pytest.mark.parametrize("width, angle", [(4, 0.0), (9, np.nan)])
def test_missing_core_or_unresolved_rotation_preserves_only_rv(width: int, angle: float) -> None:
    artery = np.zeros((18, 19), dtype=bool)
    artery[:, 5:5 + width] = True
    masks = build_arterial_masks(_topology(artery.astype(int)), artery, np.array([[angle]]))
    np.testing.assert_array_equal(masks.rv[0, 0], np.flatnonzero(artery))
    assert masks.wall[0, 0].size == 0
    assert masks.wall_left[0, 0].size == masks.wall_right[0, 0].size == 0


def test_real_sampling_plan_uses_exact_annuli_even_when_local_window_crops() -> None:
    artery = np.zeros((80, 120), dtype=bool)
    artery[38:45, 20:105] = True
    disc = OpticDisc(None, (12, 40), 8, 8)
    geometry = disc.annulus_geometry(artery.shape, number_of_radii_in_half_diagonal=12)
    plan = prepare_sampling_plan(artery, disc, geometry, window_side_pixels=3)
    masks = build_arterial_masks(plan.native, artery, plan.rotation_degrees)
    counts = np.vectorize(len, otypes=[int])(masks.rv)
    np.testing.assert_array_equal(counts, segment_mask_areas_pixels(plan.native))
    assert counts.max() > 9
    # The watershed removes the exterior rows from RV. Away from the vessel
    # ends, both full rows of I must be measured from the original DV mask.
    assert masks.radius_px == 2.0
    y, _ = np.indices(artery.shape)
    segment = artery & plan.native.annulus_masks[4]
    rv = np.flatnonzero(segment & (y >= 39) & (y <= 43))
    left = np.flatnonzero(segment & (y <= 39))
    right = np.flatnonzero(segment & (y >= 43))
    assert left.size == right.size == 24
    np.testing.assert_array_equal(masks.rv[0, 4], rv)
    np.testing.assert_array_equal(masks.wall_left[0, 4], left)
    np.testing.assert_array_equal(masks.wall_right[0, 4], right)
    np.testing.assert_array_equal(masks.wall_weights[0, 4], np.ones(48))
    fractional = build_arterial_masks(plan.native, artery, plan.rotation_degrees, radius_px=1.3)
    np.testing.assert_array_equal(fractional.wall[0, 4], masks.wall[0, 4])
    rows = y.ravel()[fractional.wall[0, 4]]
    expected_weights = np.where(np.isin(rows, [38, 44]), 1, .3)
    np.testing.assert_allclose(fractional.wall_weights[0, 4], expected_weights)
    for k, r in np.ndindex(masks.wall.shape):
        wall = masks.wall[k, r]
        assert artery.ravel()[wall].all()
        assert plan.native.annulus_masks[r].ravel()[wall].all()
        extra = np.setdiff1d(wall, masks.rv[k, r])
        assert (plan.native.labels.ravel()[extra] == 0).all()


def test_no_arteries_preserves_the_radius_axis() -> None:
    artery = np.zeros((9, 12), dtype=bool)
    topology = _topology(artery.astype(int), np.zeros((3, 9, 12), dtype=bool), ())
    masks = build_arterial_masks(topology, artery, np.empty((3, 0)))
    assert masks.rv.shape == masks.wall.shape == (0, 3)


@pytest.mark.parametrize("radius", [-1, 0, np.nan, np.inf, "1.3", True])
def test_invalid_erosion_radius(radius: object) -> None:
    artery = np.ones((9, 12), dtype=bool)
    with pytest.raises(ValueError, match="radius_px"):
        build_arterial_masks(
            _topology(artery.astype(int)), artery, np.zeros((1, 1)), radius_px=radius,
        )


def test_wrong_image_and_rotation_axes_are_rejected() -> None:
    artery = np.ones((9, 12), dtype=bool)
    topology = _topology(artery.astype(int), np.zeros((3, 9, 12), dtype=bool))
    with pytest.raises(ValueError, match="must match the native"):
        build_arterial_masks(topology, artery.T, np.zeros((3, 1)))
    with pytest.raises(ValueError, match="rotation_degrees"):
        build_arterial_masks(topology, artery, np.zeros((1, 3)))


@pytest.mark.parametrize("radius", [1., 1.3, 1.5, 2.])
def test_axis_aligned_strip_area_is_continuous_in_radius(radius):
    artery = np.zeros((24, 21), dtype=bool)
    artery[:, 6:15] = True
    mask = build_arterial_masks(
        _topology(artery.astype(int)), artery, np.zeros((1, 1)), radius_px=radius,
    )
    for side in (mask.wall_left, mask.wall_right):
        weights = mask.wall_coverage.ravel()[side[0, 0]]
        np.testing.assert_allclose(weights.sum(), 24 * radius, rtol=1e-6)
    if radius == 1.3:
        np.testing.assert_allclose(mask.wall_coverage[12, 6:15], [1, .3, 0, 0, 0, 0, 0, .3, 1])


def test_ambiguous_unlabeled_rim_pixels_are_excluded():
    artery = np.zeros((15, 21), dtype=bool)
    artery[3:12] = True
    labels = np.zeros_like(artery, dtype=int)
    labels[4:11, :10] = 1
    labels[4:11, 10:] = 2
    mask = build_arterial_masks(
        _topology(labels, branch_ids=(1, 2)), artery, np.full((1, 2), 90.),
    )
    for k in (0, 1):
        y, x = np.unravel_index(mask.wall[k, 0], artery.shape)
        rim = x[np.isin(y, [3, 11])]
        assert rim.size and not np.isin(rim, [9, 10]).any()


def test_venous_walls_follow_the_native_vein_mask_and_its_own_rotation():
    y, x = np.indices((28, 36))
    artery = (y >= 7) & (y < 14) & (x < 15)
    vein = (x >= 17) & (x < 26)
    annulus = (y >= 4) & (y < 24)
    # Both vessel classes can have branch 1. Watershed omits both rim columns.
    labels = ((x >= 18) & (x < 25)).astype(int)
    masks = build_vessel_masks(_topology(labels, annulus[None]), vein, np.array([[0.]]))
    left = annulus & vein & (x < 19)
    right = annulus & vein & (x >= 24)
    np.testing.assert_array_equal(masks.wall_left[0, 0], np.flatnonzero(left))
    np.testing.assert_array_equal(masks.wall_right[0, 0], np.flatnonzero(right))
    np.testing.assert_array_equal(masks.sampled_wall_mask, left | right)
    assert not (masks.sampled_wall_mask & artery).any()
