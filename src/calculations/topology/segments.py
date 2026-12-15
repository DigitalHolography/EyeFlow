"""Construct native branch/annulus geometry and local vessel masks."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .branch_identity import BranchIdentityResult, label_vessel_branches
from .geometry import AnnulusGeometry
from .mask_area import annulus_widths_pixels
from .optic_disc import OpticDisc
from .windows import centered_window_bounds, window_target_slices


@dataclass(frozen=True)
class SegmentTopology:
    """Map-independent locations of vessel segments.

    Arrays indexed by segment use ``(annulus, branch, ...)`` ordering.
    ``centerline`` is the full-frame skeleton used during branch identification.
    ``segment_masks`` are fixed-size local masks rather than full-frame masks.
    """

    optic_disc_center_xy: tuple[float, float]
    branches: BranchIdentityResult
    annulus_masks: np.ndarray
    segment_masks: np.ndarray
    segment_centers_xy: np.ndarray
    window_bounds_xyxy: np.ndarray
    delta_radius: np.ndarray | None = None
    optic_disc_mask: np.ndarray | None = None
    ring_settings: AnnulusGeometry | None = None

    @property
    def spatial_shape(self) -> tuple[int, int]:
        return tuple(int(size) for size in self.branches.labels.shape)

    @property
    def labels(self) -> np.ndarray:
        return self.branches.labels

    @property
    def centerline(self) -> np.ndarray:
        return self.branches.centerline

    @property
    def branch_ids(self) -> np.ndarray:
        return self.branches.branch_ids

    @property
    def branch_identity(self) -> BranchIdentityResult:
        """Compatibility name for the authoritative branch composition."""

        return self.branches

    @property
    def window_side_pixels(self) -> int:
        return int(self.segment_masks.shape[-1])

    @property
    def segment_shape(self) -> tuple[int, int]:
        return tuple(int(size) for size in self.segment_centers_xy.shape[:2])

    @property
    def valid_segments(self) -> np.ndarray:
        return np.all(np.isfinite(self.segment_centers_xy), axis=-1)


@dataclass(frozen=True)
class SegmentAnnuli:
    optic_disc_mask: np.ndarray
    masks: np.ndarray

    @classmethod
    def prepare(cls, settings: AnnulusGeometry, optic_disc_mask: np.ndarray) -> SegmentAnnuli:
        optic_disc_mask = optic_disc_mask.copy()
        masks = settings.section_masks()
        masks &= ~optic_disc_mask[None, ...]
        masks.setflags(write=False)
        optic_disc_mask.setflags(write=False)
        return cls(optic_disc_mask, masks)


def build_segment_topology(
    vessel_mask,
    optic_disc: OpticDisc,
    settings: AnnulusGeometry,
    *,
    window_size_percentile_kept: float = 0.95,
    window_side_pixels: int | None = None,
    annuli: SegmentAnnuli | None = None,
) -> SegmentTopology:
    """Find branch segments around an optic disc.

    Args:
        vessel_mask: Two-dimensional mask containing one vessel class.
        optic_disc: Authoritative optic-disc geometry in the vessel-mask frame.
        settings: Annulus placement and sampling settings.
        window_size_percentile_kept: Fraction of segment widths and heights
            represented by the automatically selected square window.
        window_side_pixels: Explicit odd window side, overriding the percentile.

    Returns:
        Geometry reusable to extract the same segments from any retinal map.
    """

    vessel = np.asarray(vessel_mask, dtype=bool)
    assert vessel.ndim == 2
    return _build_segment_topology(
        vessel,
        optic_disc,
        settings,
        window_size_percentile_kept=window_size_percentile_kept,
        window_side_pixels=window_side_pixels,
        annuli=annuli,
    )


def resize_segment_topology_windows(
    topology: SegmentTopology,
    window_side_pixels: int,
) -> SegmentTopology:
    """Rebuild local windows without repeating branch identification."""

    side = int(window_side_pixels)
    if side < 0 or (side > 0 and side % 2 == 0):
        raise ValueError("window_side_pixels must be zero or a positive odd integer.")
    if side == topology.window_side_pixels:
        return topology

    ring_count, branch_count = topology.segment_centers_xy.shape[:2]
    bounds = np.full((ring_count, branch_count, 4), -1, dtype=np.int32)
    masks = np.zeros((ring_count, branch_count, side, side), dtype=bool)
    if side:
        for ring_index, branch_index in np.argwhere(topology.valid_segments):
            center = tuple(
                int(value)
                for value in topology.segment_centers_xy[ring_index, branch_index]
            )
            segment_bounds = centered_window_bounds(
                topology.spatial_shape,
                center,
                side,
            )
            bounds[ring_index, branch_index] = segment_bounds
            target_y, target_x = window_target_slices(segment_bounds, center, side)
            x_start, x_stop, y_start, y_stop = segment_bounds
            branch_id = int(topology.branch_ids[branch_index])
            crop = (slice(y_start, y_stop), slice(x_start, x_stop))
            masks[ring_index, branch_index, target_y, target_x] = (
                topology.annulus_masks[ring_index][crop] & (topology.labels[crop] == branch_id)
            )

    return SegmentTopology(
        optic_disc_center_xy=topology.optic_disc_center_xy,
        optic_disc_mask=topology.optic_disc_mask,
        ring_settings=topology.ring_settings,
        branches=topology.branches,
        annulus_masks=topology.annulus_masks,
        segment_masks=masks,
        segment_centers_xy=topology.segment_centers_xy,
        window_bounds_xyxy=bounds,
        delta_radius=topology.delta_radius,
    )


def _build_segment_topology(
    vessel_mask: np.ndarray,
    optic_disc: OpticDisc,
    settings: AnnulusGeometry,
    *,
    window_size_percentile_kept: float,
    window_side_pixels: int | None,
    annuli: SegmentAnnuli | None,
) -> SegmentTopology:
    settings.set_image(vessel_mask.shape, optic_disc.center)
    if annuli is None:
        fallback_radius = float(settings.inner_radius_frac) * settings.radius_scale_pixels()
        disc_mask = optic_disc.centered_circle_mask_for(
            vessel_mask.shape, fallback_radius_pixels=fallback_radius,
        )
        annuli = SegmentAnnuli.prepare(settings, disc_mask)
    branches = label_vessel_branches(
        vessel_mask,
        optic_disc,
        settings,
        optic_disc_mask=annuli.optic_disc_mask,
    )
    optic_disc_center_xy = optic_disc.center
    centerline = branches.centerline
    branch_pixels = [np.nonzero(branches.labels == int(branch_id)) for branch_id in branches.branch_ids]
    side = (
        _segment_window_side(branch_pixels, annuli.masks, window_size_percentile_kept)
        if window_side_pixels is None
        else int(window_side_pixels)
    )
    if side < 0 or (side > 0 and side % 2 == 0):
        raise ValueError("window_side_pixels must be zero or a positive odd integer.")

    ring_count = int(annuli.masks.shape[0])
    branch_count = int(branches.branch_ids.size)
    delta_radius = annulus_widths_pixels(
        vessel_mask.shape,
        settings,
        ring_count,
    )
    centers = np.full((ring_count, branch_count, 2), np.nan, dtype=np.float32)
    bounds = np.full((ring_count, branch_count, 4), -1, dtype=np.int32)
    masks = np.zeros((ring_count, branch_count, side, side), dtype=bool)
    for branch_index, (branch_y, branch_x) in enumerate(branch_pixels):
        branch_centerline = centerline[branch_y, branch_x]
        for ring_index, annulus in enumerate(annuli.masks):
            active = annulus[branch_y, branch_x]
            if not active.any():
                continue
            point_y, point_x = branch_y[active], branch_x[active]
            on_centerline = branch_centerline[active]
            if on_centerline.any():
                center_y, center_x = point_y[on_centerline], point_x[on_centerline]
            else:
                center_y, center_x = point_y, point_x
            center = (
                int(np.floor(np.median(center_x) + 0.5)),
                int(np.floor(np.median(center_y) + 0.5)),
            )
            segment_bounds = centered_window_bounds(vessel_mask.shape, center, side)
            centers[ring_index, branch_index] = center
            bounds[ring_index, branch_index] = segment_bounds
            x_start, x_stop, y_start, y_stop = segment_bounds
            inside = ((point_x >= x_start) & (point_x < x_stop)
                      & (point_y >= y_start) & (point_y < y_stop))
            local_y = point_y[inside] - center[1] + side // 2
            local_x = point_x[inside] - center[0] + side // 2
            masks[ring_index, branch_index, local_y, local_x] = True

    return SegmentTopology(
        optic_disc_center_xy=tuple(float(value) for value in optic_disc_center_xy),
        optic_disc_mask=annuli.optic_disc_mask,
        ring_settings=settings,
        branches=branches,
        annulus_masks=annuli.masks,
        segment_masks=masks,
        segment_centers_xy=centers,
        window_bounds_xyxy=bounds,
        delta_radius=delta_radius,
    )


def _segment_window_side(
    branch_pixels: list[tuple[np.ndarray, np.ndarray]],
    annuli: np.ndarray,
    percentile_kept: float,
) -> int:
    percentile = float(percentile_kept)
    if not 0.0 < percentile <= 1.0:
        raise ValueError("window_size_percentile_kept must be in (0, 1].")

    widths: list[int] = []
    heights: list[int] = []
    for branch_y, branch_x in branch_pixels:
        for annulus in annuli:
            active = annulus[branch_y, branch_x]
            if not active.any():
                continue
            widths.append(int(np.ptp(branch_x[active]) + 1))
            heights.append(int(np.ptp(branch_y[active]) + 1))
    if not widths:
        return 0

    width = int(np.quantile(widths, percentile, method="higher"))
    height = int(np.quantile(heights, percentile, method="higher"))
    side = max(width, height)
    return side if side % 2 == 1 else side + 1
