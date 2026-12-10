"""Determine vessel direction from native centerline geometry."""

from __future__ import annotations

import numpy as np

from .geometry import _normalized_radius_squared
from .segments import SegmentTopology


def determine_segment_rotations(topology: SegmentTopology) -> np.ndarray:
    """Return the rotation that makes every valid vessel segment upright.

    The returned array has ``(annulus, branch)`` shape. Directions are measured
    along the existing centerline and point away from the optic disc. This
    preserves a consistent sign for later vector-basis correction.
    """

    valid_segments = topology.valid_segments
    rotations = np.full(valid_segments.shape, np.nan, dtype=np.float32)
    indexes = np.argwhere(valid_segments)
    if not indexes.size:
        return rotations

    center = topology.optic_disc_center_xy
    settings = topology.ring_settings
    if settings is None:
        radius_sq = _normalized_radius_squared(topology.spatial_shape, center)
    else:
        settings.set_image(topology.spatial_shape, center)
        radius_sq = settings.radius_squared()
    point_y, point_x = np.nonzero(topology.centerline)
    point_labels = topology.labels[point_y, point_x]
    branch_points = {}
    for branch_index in np.unique(indexes[:, 1]):
        on_branch = point_labels == topology.branch_ids[branch_index]
        branch_points[branch_index] = point_y[on_branch], point_x[on_branch]

    for annulus_index, branch_index in indexes:
        branch_y, branch_x = branch_points[branch_index]
        in_annulus = topology.annulus_masks[annulus_index, branch_y, branch_x]
        tilt = _segment_tilt(branch_y[in_annulus], branch_x[in_annulus], center, radius_sq)
        if np.isfinite(tilt):
            rotations[annulus_index, branch_index] = np.float32(tilt + 90.0)
    return rotations


def _segment_tilt(
    point_y: np.ndarray,
    point_x: np.ndarray,
    optic_disc_center_xy: tuple[float, float],
    radius_sq: np.ndarray,
) -> float:
    if point_x.size < 2:
        return float("nan")

    points = np.column_stack((point_x, point_y)).astype(np.float64)
    center = np.median(points, axis=0)
    centered = points - center
    moment = centered.T @ centered
    eigenvalues, eigenvectors = np.linalg.eigh(moment)
    if eigenvalues[-1] <= eigenvalues[0]:
        return float("nan")

    axis = eigenvectors[:, -1]
    projections = centered @ axis
    if np.ptp(projections) < 1.0:
        return float("nan")

    radii = np.sqrt(radius_sq[point_y, point_x])
    lower_projection, upper_projection = np.quantile(
        projections,
        (0.25, 0.75),
    )
    lower_radius = float(
        np.median(radii[projections <= lower_projection])
    )
    upper_radius = float(
        np.median(radii[projections >= upper_projection])
    )
    if upper_radius < lower_radius:
        axis = -axis
    elif np.isclose(upper_radius, lower_radius):
        optic_center_x, optic_center_y = optic_disc_center_xy
        radial_direction = np.asarray(
            (center[0] - optic_center_x, center[1] - optic_center_y),
            dtype=np.float64,
        )
        radial_alignment = float(np.dot(axis, radial_direction))
        if np.isclose(radial_alignment, 0.0):
            return float("nan")
        if radial_alignment < 0.0:
            axis = -axis
    return float(np.degrees(np.arctan2(axis[1], axis[0])))
