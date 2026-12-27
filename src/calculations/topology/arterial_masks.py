"""Native arterial lumen and two-sided intraluminal sampling supports."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from numbers import Integral

import numpy as np

from .morphology import DEFAULT_BACKGROUND_MASK_RADIUS_PX, erode_background_mask
from .segments import SegmentTopology


@dataclass(frozen=True)
class ArterialMasks:
    """Sparse native supports in public (branch, radius) order.

    Each entry holds 1-D C-order indices into the original (y, x) frame.
    Left and right refer to the upright sampling frame, not eye laterality.
    """

    rv: np.ndarray
    wall_left: np.ndarray
    wall_right: np.ndarray

    @cached_property
    def wall(self) -> np.ndarray:
        """Return bilateral I support. Keep single-sided evidence separate for QC."""
        combined = np.empty(self.rv.shape, dtype=object)
        for index in np.ndindex(combined.shape):
            left, right = self.wall_left[index], self.wall_right[index]
            combined[index] = (
                np.union1d(left, right) if left.size and right.size else np.empty(0, dtype=np.intp)
            )
        return combined


def _wall_sides(
    candidates: np.ndarray,
    artery: np.ndarray,
    core: np.ndarray,
    labels: np.ndarray,
    branch_id: int,
    rotation_degrees: float,
    radius_px: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Accept lateral edges backed by a core on the same anatomical branch."""
    if not candidates.size or not np.isfinite(rotation_degrees):
        return candidates[:0], candidates[:0]

    # Increasing x after the sampling plan's rotation corresponds to
    # (cos(theta), sin(theta)) in native (x, y). Inspect native pixels only.
    theta = np.deg2rad(rotation_degrees)
    right_xy = np.array([np.cos(theta), np.sin(theta)])
    offsets = np.rint(np.arange(1, radius_px + 1)[:, None] * right_xy).astype(np.intp)
    y, x = np.unravel_index(candidates, artery.shape)
    height, width = artery.shape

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
            exits[inside] = ~artery[coords]
            active[inside] &= ~exits[inside]
            reaches_core[inside] |= core[coords] & (labels[coords] == branch_id)
            active[inside] &= ~reaches_core[inside]
        return exits, reaches_core

    left_exit, left_core = trace(-1)
    right_exit, right_core = trace(1)
    return candidates[left_exit & right_core], candidates[right_exit & left_core]


def build_arterial_masks(
    topology: SegmentTopology,
    artery_mask: np.ndarray,
    rotation_degrees: np.ndarray,
    *,
    radius_px: int = DEFAULT_BACKGROUND_MASK_RADIUS_PX,
) -> ArterialMasks:
    """Intersect the full arterial lumen and its inner edge with each segment.

    RV uses the branch labels and complete annuli used by SegmentMaskArea.
    Erode before clipping to a branch or annulus so their cuts cannot become
    vessel walls. A strip must face observed background across the vessel and
    have an eroded core on the opposite side. Unresolved directions or narrow
    vessels retain their lumen samples, with no bilateral inner reference.
    """
    if isinstance(radius_px, bool) or not isinstance(radius_px, Integral) or radius_px < 1:
        raise ValueError("radius_px must be a positive integer.")
    artery = np.asarray(artery_mask, dtype=bool)
    labels = np.asarray(topology.labels)
    annuli = np.asarray(topology.annulus_masks, dtype=bool)
    branches = np.asarray(topology.branch_ids)
    rotations = np.asarray(rotation_degrees, dtype=float)
    if artery.ndim != 2 or artery.shape != labels.shape:
        raise ValueError("artery_mask must match the native (y, x) label image.")
    if annuli.ndim != 3 or annuli.shape[1:] != artery.shape:
        raise ValueError("annulus_masks must have shape (radius, y, x) matching artery_mask.")
    if (branches.ndim != 1 or branches.dtype.kind not in "iu" or np.any(branches <= 0)
            or np.unique(branches).size != branches.size):
        raise ValueError("branch_ids must be distinct positive integers.")
    if rotations.shape != (len(annuli), len(branches)):
        raise ValueError("rotation_degrees must have shape (radius, branch).")

    shape = len(branches), len(annuli)
    rv = np.empty(shape, dtype=object)
    left = np.empty(shape, dtype=object)
    right = np.empty(shape, dtype=object)
    core = erode_background_mask(artery, int(radius_px))
    inner = (artery ^ core).ravel()
    for k, branch_id in enumerate(branches):
        branch = np.flatnonzero(artery & (labels == branch_id))
        y, x = np.unravel_index(branch, artery.shape)
        for r, annulus in enumerate(annuli):
            pixels = branch[annulus[y, x]]
            rv[k, r] = pixels
            left[k, r], right[k, r] = _wall_sides(
                pixels[inner[pixels]], artery, core, labels, int(branch_id),
                rotations[r, k], int(radius_px),
            )
    return ArterialMasks(rv, left, right)
