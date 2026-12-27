"""Native retinal vessel lumen and two-sided intraluminal sampling supports."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from math import isclose
from numbers import Real

import numpy as np
from scipy import ndimage as ndi

from .segments import SegmentTopology

WALL_RADIUS_PX = 1.0
SUBPIXELS_PER_AXIS = 10


@dataclass(frozen=True)
class SegmentQC:
    """Static geometry on the (branch, radius) grid, in native pixel units."""

    vessel_width_px: np.ndarray
    wall_area_fraction: np.ndarray
    core_area_px2: np.ndarray


@dataclass(frozen=True)
class VesselMasks:
    """Sparse native supports in public (branch, radius) order.

    Each entry holds 1-D C-order indices into the original (y, x) frame.
    Left and right refer to the upright sampling frame, not eye laterality.
    """

    rv: np.ndarray
    wall_left: np.ndarray
    wall_right: np.ndarray
    wall_coverage: np.ndarray
    radius_px: float
    qc: SegmentQC | None = None

    @cached_property
    def sampled_wall_mask(self) -> np.ndarray:
        """Union of both sides of the segments actually used for the W channels."""
        support = np.zeros(self.wall_coverage.shape, dtype=bool)
        for indices in self.wall.flat:
            support.flat[indices] = True
        return support

    @cached_property
    def wall_weights(self) -> np.ndarray:
        """Fractional areas in exactly the same order as the bilateral indices."""
        weights = np.empty(self.rv.shape, dtype=object)
        for index in np.ndindex(weights.shape):
            weights[index] = self.wall_coverage.ravel()[self.wall[index]]
        return weights

    @cached_property
    def wall(self) -> np.ndarray:
        """Return bilateral W support. Keep single-sided evidence separate for QC."""
        combined = np.empty(self.rv.shape, dtype=object)
        for index in np.ndindex(combined.shape):
            left, right = self.wall_left[index], self.wall_right[index]
            combined[index] = (
                np.union1d(left, right) if left.size and right.size else np.empty(0, dtype=np.intp)
            )
        return combined


# Single-class API retained for callers of the arterial export.
ArterialMasks = VesselMasks


def _wall_coverage(vessel: np.ndarray, radius_px: float) -> np.ndarray:
    """Area removed by disk erosion of a union of native pixel squares.

    Sample 10×10 centers per pixel. At each center the disk must fit inside
    the lumen. Group identical sets of intersected squares to run only native
    image erosions, avoiding a 100× enlarged image or resampling the powers.
    """
    half = int(np.ceil(radius_px))
    offsets = np.arange(-half, half + 1)
    centers = (np.arange(SUBPIXELS_PER_AXIS) + 0.5) / SUBPIXELS_PER_AXIS - 0.5
    # Squared distance from a sample to each neighboring unit interval.
    d2 = np.maximum(0, np.abs(centers[:, None] - offsets) - 0.5) ** 2
    disks = d2[:, None, :, None] + d2[None, :, None, :] < radius_px ** 2
    footprints, counts = np.unique(
        disks.reshape(-1, offsets.size, offsets.size), axis=0, return_counts=True,
    )
    removed = np.zeros(vessel.shape, dtype=np.float32)
    for footprint, count in zip(footprints, counts):
        # The field boundary is not an observed vessel wall.
        retained = ndi.binary_erosion(vessel, structure=footprint, border_value=1)
        removed[vessel & ~retained] += count
    return removed / SUBPIXELS_PER_AXIS ** 2


def _wall_labels(vessel: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """Recover the exterior vessel pixel layer cleared by branch watershed.

    Keep the RV labels intact. For W only, assign an unlabeled boundary
    pixel if all adjacent labeled vessel pixels agree on the branch.
    Never grow through a branch split, across a gap, or outside the vessel.
    """
    rim = vessel & (labels == 0) & ~ndi.binary_erosion(vessel, border_value=1)
    highest = ndi.maximum_filter(labels, size=3)
    lowest = ndi.minimum_filter(np.where(labels > 0, labels, np.inf), size=3)
    return np.where(rim & (highest == lowest), highest, labels)


def _transverse_axis(rotation_degrees: float) -> np.ndarray:
    """Direction of increasing x in the upright sampling frame, in native (x,y)."""
    theta = np.deg2rad(rotation_degrees)
    return np.array([np.cos(theta), np.sin(theta)])


def _segment_width(
    pixels: np.ndarray, centerline: np.ndarray, vessel: np.ndarray,
    labels: np.ndarray, branch_id: int, rotation_degrees: float,
) -> float:
    """Median transverse chord through segment centerline pixels, in native pixels.

    Measure to the first observed exterior on both sides, beyond the annulus
    if necessary. Discard chords cut by the frame or an ambiguous branch.
    """
    if not np.isfinite(rotation_degrees):
        return np.nan
    seeds = pixels[centerline.ravel()[pixels]]
    if seeds.size < 2:
        # The projection fallback can point along a clipped vessel tip.
        # Require enough native centerline points to establish a direction.
        return np.nan

    dx, dy = _transverse_axis(rotation_degrees)
    step_x, step_y = int(np.sign(dx)), int(np.sign(dy))
    # Distance along the chord between successive vertical/horizontal grid lines.
    tx = 1.0 / abs(dx) if dx else np.inf
    ty = 1.0 / abs(dy) if dy else np.inf
    height, width = vessel.shape

    def to_edge(x: int, y: int, sign: int) -> float:
        next_x, next_y = tx / 2, ty / 2
        while True:
            distance = min(next_x, next_y)
            # At a corner enter the diagonal cell, skipping zero-length contacts.
            if isclose(next_x, distance, rel_tol=1e-12):
                x += sign * step_x
                next_x += tx
            if isclose(next_y, distance, rel_tol=1e-12):
                y += sign * step_y
                next_y += ty
            if not (0 <= x < width and 0 <= y < height):
                return np.nan
            if not vessel[y, x]:
                return distance
            if labels[y, x] != branch_id:
                return np.nan

    chords: list[float] = []
    for pixel in seeds:
        y, x = divmod(int(pixel), width)
        chord = to_edge(x, y, -1) + to_edge(x, y, 1)
        if np.isfinite(chord):
            chords.append(chord)
    return float(np.median(chords)) if chords else np.nan


def _wall_sides(
    candidates: np.ndarray,
    vessel: np.ndarray,
    core: np.ndarray,
    labels: np.ndarray,
    branch_id: int,
    rotation_degrees: float,
    reach: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Accept lateral edges backed by a core on the same anatomical branch."""
    if not candidates.size or not np.isfinite(rotation_degrees):
        return candidates[:0], candidates[:0]

    right_xy = _transverse_axis(rotation_degrees)
    offsets = np.rint(np.arange(1, reach + 1)[:, None] * right_xy).astype(np.intp)
    y, x = np.unravel_index(candidates, vessel.shape)
    height, width = vessel.shape

    def trace(sign: int) -> tuple[np.ndarray, np.ndarray]:
        """Trace to the first exit, ignoring any unobserved out-of-frame edge."""
        active = np.ones(candidates.size, dtype=bool)
        reaches_core = np.zeros_like(active)
        exits = np.zeros_like(active)
        for dx, dy in sign * offsets:
            yy, xx = y + dy, x + dx
            active &= (yy >= 0) & (yy < height) & (xx >= 0) & (xx < width)
            inside = np.flatnonzero(active)
            coords = yy[inside], xx[inside]
            exits[inside] = ~vessel[coords]
            same_branch = labels[coords] == branch_id
            active[inside] &= ~exits[inside] & same_branch
            reaches_core[inside] |= core[coords] & same_branch
            active[inside] &= ~reaches_core[inside]
        return exits, reaches_core

    left_exit, left_core = trace(-1)
    right_exit, right_core = trace(1)
    return candidates[left_exit & right_core], candidates[right_exit & left_core]


def build_vessel_masks(
    topology: SegmentTopology,
    vessel_mask: np.ndarray,
    rotation_degrees: np.ndarray,
    *,
    radius_px: float = WALL_RADIUS_PX,
) -> VesselMasks:
    """Intersect one vessel class's native lumen and its inner edge with each segment.

    RV uses the branch labels and complete annuli used by SegmentMaskArea.
    Erode before clipping to a branch or annulus so their cuts cannot become
    vessel walls. A strip must face observed background across the vessel and
    have an eroded core on the opposite side. Unresolved directions or narrow
    vessels retain their lumen samples, with no bilateral inner reference.
    """
    if (isinstance(radius_px, bool) or not isinstance(radius_px, Real)
            or not np.isfinite(radius_px) or radius_px <= 0):
        raise ValueError("radius_px must be finite and positive.")
    vessel = np.asarray(vessel_mask, dtype=bool)
    labels = np.asarray(topology.labels)
    annuli = np.asarray(topology.annulus_masks, dtype=bool)
    branches = np.asarray(topology.branch_ids)
    rotations = np.asarray(rotation_degrees, dtype=float)
    if vessel.ndim != 2 or vessel.shape != labels.shape:
        raise ValueError("vessel_mask must match the native (y, x) label image.")
    if annuli.ndim != 3 or annuli.shape[1:] != vessel.shape:
        raise ValueError("annulus_masks must have shape (radius, y, x) matching vessel_mask.")
    if (branches.ndim != 1 or branches.dtype.kind not in "iu" or np.any(branches <= 0)
            or np.unique(branches).size != branches.size):
        raise ValueError("branch_ids must be distinct positive integers.")
    if rotations.shape != (len(annuli), len(branches)):
        raise ValueError("rotation_degrees must have shape (radius, branch).")

    shape = len(branches), len(annuli)
    rv = np.empty(shape, dtype=object)
    left = np.empty(shape, dtype=object)
    right = np.empty(shape, dtype=object)
    width = np.full(shape, np.nan)
    wall_fraction = np.full(shape, np.nan)
    core_area = np.full(shape, np.nan)
    coverage = _wall_coverage(vessel, radius_px)
    core = vessel & (coverage == 0)
    wall_labels = _wall_labels(vessel, labels)
    # Include partial pixels on diagonal edges when tracing to an intact core.
    reach = int(np.ceil(radius_px + np.sqrt(2)))
    for k, branch_id in enumerate(branches):
        branch = np.flatnonzero(vessel & (labels == branch_id))
        # Include the uniquely assigned rim for geometry, without changing RV.
        native = np.flatnonzero(vessel & (wall_labels == branch_id))
        for r, annulus in enumerate(annuli):
            rv[k, r] = branch[annulus.ravel()[branch]]
            if not rv[k, r].size:
                left[k, r] = right[k, r] = branch[:0]
                continue
            segment = native[annulus.ravel()[native]]
            fractions = coverage.ravel()[segment]
            left[k, r], right[k, r] = _wall_sides(
                segment[fractions > 0], vessel, core, wall_labels, int(branch_id),
                rotations[r, k], reach,
            )
            width[k, r] = _segment_width(
                rv[k, r], topology.centerline, vessel, wall_labels, int(branch_id), rotations[r, k],
            )
            # Erosion removes area even where the side checks reject a W sample.
            core_area[k, r] = segment.size - fractions.sum(dtype=np.float64)
            if left[k, r].size and right[k, r].size:
                accepted = np.union1d(left[k, r], right[k, r])
                wall_fraction[k, r] = coverage.ravel()[accepted].sum(dtype=np.float64) / segment.size
    qc = SegmentQC(width, wall_fraction, core_area)
    return VesselMasks(rv, left, right, coverage, float(radius_px), qc)


def build_arterial_masks(
    topology: SegmentTopology,
    artery_mask: np.ndarray,
    rotation_degrees: np.ndarray,
    *,
    radius_px: float = WALL_RADIUS_PX,
) -> VesselMasks:
    """Build the arterial grid with the same geometry used for veins."""
    return build_vessel_masks(topology, artery_mask, rotation_degrees, radius_px=radius_px)
