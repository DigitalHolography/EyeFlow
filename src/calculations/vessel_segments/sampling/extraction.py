"""Extract padded scalar or component-valued patches using native topology."""

from __future__ import annotations

import numpy as np

from calculations.topology.segments import SegmentTopology
from calculations.topology.windows import window_target_slices



def extract_segment(
    data_map,
    topology: SegmentTopology,
    ring_index: int,
    branch_index: int,
    *,
    spatial_axes: tuple[int, int] = (-2, -1),
) -> np.ndarray:
    """Extract one padded segment while retaining all non-spatial axes."""

    shape = tuple(int(size) for size in data_map.shape)
    y_axis, x_axis = _normalized_spatial_axes(len(shape), spatial_axes)
    assert (shape[y_axis], shape[x_axis]) == topology.spatial_shape
    side = topology.window_side_pixels
    index = (int(ring_index), int(branch_index))
    window = None
    if side and np.isfinite(topology.segment_centers_xy[index]).all():
        window = _segment_window(topology, index, len(shape), (y_axis, x_axis), side)
    return _extract_window(data_map, (y_axis, x_axis), side, window)


def _segment_window(topology, index, ndim, axes, side):
    y_axis, x_axis = axes
    bounds = topology.window_bounds_xyxy[index]
    center = topology.segment_centers_xy[index]
    source_slices = [slice(None)] * ndim
    source_slices[x_axis] = slice(int(bounds[0]), int(bounds[1]))
    source_slices[y_axis] = slice(int(bounds[2]), int(bounds[3]))
    return tuple(source_slices), window_target_slices(bounds, center, side)


def _extract_window(data_map, axes, side, window):
    nonspatial_shape = tuple(int(size) for axis, size in enumerate(data_map.shape) if axis not in axes)
    extracted = np.full((*nonspatial_shape, side, side), np.nan, dtype=np.float32)
    if window is not None:
        source_slices, (target_y, target_x) = window
        source = np.asarray(data_map[source_slices], dtype=np.float32)
        extracted[..., target_y, target_x] = np.moveaxis(source, axes, (-2, -1))
    return extracted


def _normalized_spatial_axes(
    dimension_count: int,
    spatial_axes: tuple[int, int],
) -> tuple[int, int]:
    if dimension_count < 2:
        raise ValueError("data_map must contain two spatial axes.")
    y_axis, x_axis = (int(axis) % dimension_count for axis in spatial_axes)
    if y_axis == x_axis:
        raise ValueError("spatial_axes must identify two different axes.")
    return y_axis, x_axis
