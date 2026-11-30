"""Per-beat rotated velocity maps and segment-mask output packing."""

from __future__ import annotations

from collections import deque
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter

import numpy as np

from calculations.blood_flow_velocity.signal_analysis.per_beat._signal_utils import (
    normalize_cycle_boundaries,
)
from calculations.compute_backend import optional_cupy_backend
from calculations.math import interpft_axis0, next_power_of_two
from runtime_limits import cap_parallel_jobs
from utils.logger import Logger

from .display_range import SEGMENT_VIDEO_BEAT_INDEX, temporal_median_display_range

_MAX_PARALLEL_SEGMENT_INTERPOLATIONS = 8
_GPU_INTERPOLATION_SCRATCH_BYTES = 64 * 1024**2
_HOST_INTERPOLATION_OUTPUT_BYTES = 128 * 1024**2
# Short temporal FFTs are faster on the threaded CPU once host transfers and
# serialization are included.
_MIN_GPU_MAP_TIME_COUNT = 64


def prepare_segment_velocity_maps_per_beat(
    artery_segments,
    vein_segments,
    cycle_boundary_indexes,
    *,
    index_base: int = 0,
    array_allocator=None,
    video_ranges: dict[str, np.ndarray] | None = None,
) -> tuple[np.ndarray | None, np.ndarray | None]:
    """Interpolate maps and optionally collect per-vessel AVI display ranges."""

    outputs = []
    for vessel, segments in (("artery", artery_segments), ("vein", vein_segments)):
        ranges = None
        if video_ranges is not None and segments is not None:
            ranges = np.empty((*segments.profile.segment_shape, 2), dtype=np.float32)
            video_ranges[vessel] = ranges
        outputs.append(
            _prepare_vessel_velocity_maps_per_beat(
                segments,
                cycle_boundary_indexes,
                index_base=index_base,
                array_allocator=array_allocator,
                video_ranges=ranges,
            )
        )
    return outputs[0], outputs[1]


def _prepare_vessel_velocity_maps_per_beat(
    segments,
    cycle_boundary_indexes,
    *,
    index_base: int,
    array_allocator=None,
    video_ranges: np.ndarray | None = None,
) -> np.ndarray | None:
    if segments is None:
        return None
    profile = segments.profile
    retained = profile.require_maps()
    maps = retained.values
    compact_arguments = (
        {
            "segment_indexes": retained.indexes,
            "radius_count": profile.segment_shape[0],
            "branch_count": profile.segment_shape[1],
        }
        if maps.ndim == 4
        else {}
    )
    return interpolate_velocity_maps_per_beat(
        maps,
        cycle_boundary_indexes,
        index_base=index_base,
        array_allocator=array_allocator,
        video_ranges=video_ranges,
        **compact_arguments,
    )


def interpolate_velocity_maps_per_beat(
    velocity_maps: np.ndarray,
    cycle_boundary_indexes,
    *,
    index_base: int = 0,
    segment_indexes: np.ndarray | None = None,
    radius_count: int | None = None,
    branch_count: int | None = None,
    array_allocator=None,
    video_ranges: np.ndarray | None = None,
) -> np.ndarray:
    """Interpolate dense or compact maps to the serialized output layout.

    Compact input has shape ``(segment, frame, y, x)`` and is paired with a
    ``(segment, 2)`` radius/branch index table. Dense legacy input with shape
    ``(radius, branch, frame, y, x)`` remains supported.

    If given, ``video_ranges[radius, branch]`` receives the first beat's
    temporal-median extrema. Missing tiles use (+inf, -inf). Failed range
    measurements use NaNs so the renderer can recover them from the maps.
    """
    maps = velocity_maps if hasattr(velocity_maps, "shape") else np.asarray(velocity_maps, dtype=np.float32)
    if maps.ndim == 5:
        (
            resolved_radius_count,
            resolved_branch_count,
            frame_count,
            y_count,
            x_count,
        ) = maps.shape
        indexed_rows = [
            (radius_index, branch_index, (radius_index, branch_index))
            for radius_index in range(resolved_radius_count)
            for branch_index in range(resolved_branch_count)
        ]
    elif maps.ndim == 4:
        if segment_indexes is None or radius_count is None or branch_count is None:
            raise ValueError(
                "Compact velocity maps require segment_indexes, radius_count, "
                "and branch_count."
            )
        resolved_radius_count = int(radius_count)
        resolved_branch_count = int(branch_count)
        if resolved_radius_count < 0 or resolved_branch_count < 0:
            raise ValueError("radius_count and branch_count must be non-negative.")
        indexes = np.asarray(segment_indexes, dtype=np.int32)
        if indexes.shape != (maps.shape[0], 2):
            raise ValueError(
                "segment_indexes must have shape (segment, 2) matching maps."
            )
        if indexes.size:
            if (
                np.any(indexes[:, 0] < 0)
                or np.any(indexes[:, 0] >= resolved_radius_count)
                or np.any(indexes[:, 1] < 0)
                or np.any(indexes[:, 1] >= resolved_branch_count)
            ):
                raise ValueError("segment_indexes contain an out-of-range index.")
            if np.unique(indexes, axis=0).shape[0] != indexes.shape[0]:
                raise ValueError("segment_indexes must not contain duplicates.")
        _, frame_count, y_count, x_count = maps.shape
        indexed_rows = [
            (int(radius_index), int(branch_index), (row_index,))
            for row_index, (radius_index, branch_index) in enumerate(indexes)
        ]
    else:
        raise ValueError(
            "velocity maps must have dense (radius, branch, frame, y, x) or "
            "compact (segment, frame, y, x) shape."
        )

    if video_ranges is not None:
        if video_ranges.shape != (resolved_radius_count, resolved_branch_count, 2):
            raise ValueError("Video range table must match the radius/branch grid.")
        video_ranges[...] = (np.inf, -np.inf)

    boundaries = normalize_cycle_boundaries(
        cycle_boundary_indexes,
        frame_count,
        index_base=index_base,
    )
    beat_count = boundaries.size - 1
    time_count = next_power_of_two(int(np.max(np.diff(boundaries))))
    shape = (
        x_count,
        y_count,
        time_count,
        beat_count,
        resolved_branch_count,
        resolved_radius_count,
    )
    output = np.empty(shape, dtype=np.float32) if array_allocator is None else array_allocator(shape)
    output.fill(np.nan)
    backend = optional_cupy_backend()
    if time_count < _MIN_GPU_MAP_TIME_COUNT:
        backend = None
    if backend is not None:
        Logger.log(
            f"Interpolating {len(indexed_rows)} per-beat velocity maps over "
            f"{beat_count} beats with CuPy/CUDA."
        )

    def interpolate_beat(job):
        radius_index, branch_index, index, beat_index = job
        start = int(boundaries[beat_index])
        stop = int(boundaries[beat_index + 1]) + 1
        values = maps[(*index, slice(start, stop))]
        interpolated = interpft_axis0(values, time_count + 1)[:-1].transpose(2, 1, 0)
        bounds = None
        if video_ranges is not None and beat_index == SEGMENT_VIDEO_BEAT_INDEX:
            bounds = _measure_video_range(interpolated, axis=2)
        return job, interpolated, bounds

    def write_beat(result):
        (radius, branch, _index, beat), values, bounds = result
        if video_ranges is not None and beat == SEGMENT_VIDEO_BEAT_INDEX:
            video_ranges[radius, branch] = bounds if bounds is not None else np.nan
        output[:, :, :, beat, branch, radius] = values

    if backend is not None:
        last_progress = perf_counter()
        for completed, (radius_index, branch_index, index) in enumerate(indexed_rows, 1):
            try:
                bounds = _interpolate_segment_gpu(
                    maps, boundaries, time_count, output, radius_index,
                    branch_index, backend.cupy, source_index=index,
                    collect_video_range=video_ranges is not None,
                )
                if video_ranges is not None:
                    video_ranges[radius_index, branch_index] = bounds if bounds is not None else np.nan
            except Exception as exc:  # optional CUDA kernels may fail
                Logger.log_debug(
                    "CuPy segment-map interpolation failed; using CPU fallback: "
                    f"{type(exc).__name__}: {exc}"
                )
                for beat in range(beat_count):
                    write_beat(interpolate_beat((radius_index, branch_index, index, beat)))
            now = perf_counter()
            if completed == len(indexed_rows) or now - last_progress >= 5:
                Logger.log(f"Per-beat velocity maps: {completed}/{len(indexed_rows)} segments complete.")
                last_progress = now
        return output

    # FFT scratch and pending results are bounded independently of the public
    # output shape. Only this owning thread writes the output HDF5 dataset.
    source_length = int(np.max(np.diff(boundaries))) + 1
    job_bytes = x_count * y_count * 4 * (2 * source_length + 4 * (time_count + 1))
    if job_bytes > 512 * 2**20:
        raise MemoryError("One segment/beat FFT exceeds the 512 MiB working-memory allowance.")
    worker_count = min(_segment_map_worker_count(len(indexed_rows)),
                       max(1, 512 * 2**20 // max(1, job_bytes)))
    jobs = iter((radius, branch, index, beat)
                for radius, branch, index in indexed_rows for beat in range(beat_count))
    if worker_count == 1:
        for job in jobs:
            write_beat(interpolate_beat(job))
    else:
        with ThreadPoolExecutor(max_workers=worker_count, thread_name_prefix="segment-map") as executor:
            pending = deque()
            for _ in range(worker_count):
                job = next(jobs, None)
                if job is not None:
                    pending.append(executor.submit(interpolate_beat, job))
            while pending:
                write_beat(pending.popleft().result())
                job = next(jobs, None)
                if job is not None:
                    pending.append(executor.submit(interpolate_beat, job))
    return output


def _interpolate_segment_gpu(
    maps, boundaries, time_count, output, radius_index, branch_index, cupy, *,
    source_index=(), collect_video_range=False,
) -> np.ndarray | None:
    """Fourier-resample bounded pixel batches, including shared beat endpoints."""

    write_beat = getattr(output, "write_aligned_block", output.__setitem__)
    y_count, x_count = maps.shape[-2:]
    lengths = np.diff(boundaries) + 1
    if np.all(lengths == time_count + 1):
        # Avoid device transfers when every beat requires only a copy.
        bounds = None
        for beat_index, start in enumerate(boundaries[:-1]):
            values = maps[(*source_index, slice(int(start), int(start) + time_count))].transpose(2, 1, 0)
            if collect_video_range and beat_index == SEGMENT_VIDEO_BEAT_INDEX:
                bounds = _measure_video_range(np.asarray(values, dtype=np.float32), axis=2)
            write_beat((slice(None), slice(None), slice(None), beat_index, branch_index, radius_index),
                       values)
        return bounds

    beat_count = lengths.size
    # Upload each spatial batch once, retaining all of its resampled beats until
    # one download. Budget the resident source/results plus Fourier temporaries;
    # the persistent six-dimensional host output is outside this scratch budget.
    bytes_per_pixel = (
        4 * (maps.shape[len(source_index)] + time_count * beat_count)
        + 32 * (int(lengths.max()) + time_count + 1)
    )
    batch_width = _GPU_INTERPOLATION_SCRATCH_BYTES // (bytes_per_pixel * max(y_count, 1))
    if batch_width < 1:
        raise MemoryError("One segment-map column exceeds the GPU interpolation scratch budget.")

    # The final HDF5 chunks span the full width and hold one beat. Assemble
    # complete beats before writing to keep column batches from rewriting them.
    beat_bytes = max(1, x_count * y_count * time_count * np.dtype(np.float32).itemsize)
    buffer_beats = min(beat_count, _HOST_INTERPOLATION_OUTPUT_BYTES // beat_bytes)
    assembled = (
        np.empty((buffer_beats, x_count, y_count, time_count), dtype=np.float32)
        if buffer_beats and not isinstance(output, np.ndarray) else None
    )
    beats_per_group = buffer_beats if assembled is not None else beat_count
    tile_ranges = [] if collect_video_range else None
    for first in range(0, beat_count, beats_per_group):
        last = min(beat_count, first + beats_per_group)
        frame_start = int(boundaries[first])
        frame_stop = int(boundaries[last]) + 1
        for x_start in range(0, x_count, batch_width):
            columns = slice(x_start, min(x_count, x_start + batch_width))
            source = cupy.asarray(
                maps[(*source_index, slice(frame_start, frame_stop), slice(None), columns)],
                dtype=cupy.float32,
            )
            results = cupy.empty(
                (time_count, last - first, y_count, columns.stop - columns.start),
                dtype=cupy.float32,
            )
            for offset, beat in enumerate(range(first, last)):
                start = int(boundaries[beat]) - frame_start
                stop = int(boundaries[beat + 1]) + 1 - frame_start
                results[:, offset] = interpft_axis0(
                    source[start:stop], time_count + 1, array_module=cupy,
                )[:-1]
            del source
            if tile_ranges is not None and first <= SEGMENT_VIDEO_BEAT_INDEX < last:
                bounds = _measure_video_range(
                    results[:, SEGMENT_VIDEO_BEAT_INDEX - first].transpose(2, 1, 0),
                    axis=2, array_module=cupy,
                )
                if bounds is None:
                    tile_ranges = None
                else:
                    tile_ranges.append(bounds)
            downloaded = cupy.asnumpy(results)
            if assembled is None:
                output[columns, :, :, first:last, branch_index, radius_index] = (
                    downloaded.transpose(3, 2, 0, 1)
                )
            else:
                assembled[:last - first, columns] = downloaded.transpose(1, 3, 2, 0)
            del results, downloaded
        if assembled is not None:
            for offset, beat in enumerate(range(first, last)):
                write_beat((slice(None), slice(None), slice(None), beat, branch_index, radius_index),
                           assembled[offset])
    if tile_ranges:
        try:
            ranges = cupy.asnumpy(cupy.stack(tile_ranges))
            return np.asarray((np.min(ranges[:, 0]), np.max(ranges[:, 1])), dtype=np.float32)
        except Exception as exc:  # AVI statistics must not change the scientific output.
            Logger.log_debug(f"Could not collect CUDA velocity display ranges: {exc}")
    return None


def _measure_video_range(values, *, axis: int, array_module=np):
    try:
        return temporal_median_display_range(values, axis=axis, array_module=array_module)
    except Exception as exc:  # Allow the AVI exporter to recover with an on-demand scan.
        Logger.log_debug(f"Could not measure the velocity display range: {exc}")
        return None


def _segment_map_worker_count(segment_count: int) -> int:
    if segment_count <= 1:
        return 1
    return min(
        segment_count,
        cap_parallel_jobs(_MAX_PARALLEL_SEGMENT_INTERPOLATIONS),
    )
