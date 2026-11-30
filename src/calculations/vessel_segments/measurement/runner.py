"""Generic profile measurements on vessel-aligned signal-map segments."""

from __future__ import annotations

from collections.abc import Callable, Mapping, MutableMapping
from time import perf_counter

import numpy as np

from calculations.compute_backend import optional_cupy_backend
from runtime_limits import cap_parallel_jobs
from utils.logger import Logger

from calculations.topology.geometry import AnnulusGeometry
from calculations.topology.optic_disc import OpticDisc

from ..sampling.cache import TopologyCacheKey
from ..sampling.transforms import dilate_segment_masks
from ..sampling.models import SegmentSamplingPlan
from ..sampling.preparation import prepare_sampling_plans, resolve_segment_rotations
from ..sampling.streaming import prepare_segment_chunks
from .accumulator import SegmentProfileAccumulator
from .models import SegmentMeasurements, SegmentMeasurementSettings

SegmentObserver = Callable[[int, int, slice, object, np.ndarray], None]
SegmentObserverFactory = Callable[[str, SegmentSamplingPlan], SegmentObserver | None]


def analyze_segment_profiles(
    signal_map,
    vessel_masks: Mapping[str, object],
    optic_disc: OpticDisc,
    ring_settings: AnnulusGeometry,
    profile_settings,
    *,
    source_id: str = "",
    topology_cache: MutableMapping[TopologyCacheKey, object] | None = None,
    retain_segment_maps: bool = False,
    compute_transverse_profiles: bool = True,
    compute_longitudinal_profiles: bool = True,
    transverse_mask_dilation_pixels: int | Mapping[str, int] = 0,
    prepared_topologies: Mapping[str, SegmentSamplingPlan] | None = None,
    transform_mode: str = "fused",
    post_interpolation=None,
    temporal_halo: int = 0,
    scratch_array_count: int | None = None,
    segment_observer_factory: SegmentObserverFactory | None = None,
    map_allocator=None,
) -> dict[str, SegmentMeasurements]:
    """Measure profiles from a time-varying scalar map for each vessel mask.

    Disable either profile direction when consumers need only segment signals;
    omitted arrays are represented by ``None``.
    """

    settings = SegmentMeasurementSettings.from_value(profile_settings)
    masks = {
        str(name): np.asarray(mask, dtype=bool)
        for name, mask in vessel_masks.items()
    }
    if not masks:
        return {}
    for mask in masks.values():
        _validate_signal_map(signal_map, mask)

    backend = optional_cupy_backend()
    Logger.log(
        "Segment-profile compute backend: "
        + ("CuPy/CUDA" if backend is not None else "CPU/SciPy")
        + "."
    )
    Logger.log(
        "Segment-profile input: "
        f"map_shape={tuple(int(size) for size in signal_map.shape)}, "
        f"map_type={type(signal_map).__name__}, vessels={tuple(masks)}."
    )
    topology_started = perf_counter()
    if prepared_topologies is None:
        topologies = prepare_sampling_plans(
            masks,
            optic_disc,
            ring_settings,
            source_id=source_id,
            cache=topology_cache,
            window_size_percentile_kept=settings.submask_size_percentile_kept,
        )
        topologies = {
            name: resolve_segment_rotations(
                topology,
                signal_map,
                working_memory_mb=settings.working_memory_mb,
            )
            for name, topology in topologies.items()
        }
    else:
        topologies = dict(prepared_topologies)
        if set(topologies) != set(masks):
            raise ValueError("prepared_topologies must match vessel mask names.")
    Logger.log_perf(
        f"stage=segment_topology_preparation duration={perf_counter() - topology_started:.3f}s"
    )

    results: dict[str, SegmentMeasurements] = {}
    for name, topology in topologies.items():
        geometry = topology.native
        Logger.log(
            f"Preparing {name} segments: radii={geometry.annulus_masks.shape[0]}, "
            f"branches={geometry.branch_ids.size}, "
            f"valid_segments={int(np.count_nonzero(geometry.valid_segments))}, "
            f"native_window={geometry.window_side_pixels}px."
        )
        worker_count = _profile_worker_count(
            int(np.count_nonzero(geometry.valid_segments)),
            keep_on_device=backend is not None,
        )
        segments = prepare_segment_chunks(
            signal_map,
            topology,
            worker_count=worker_count,
            working_memory_mb=settings.working_memory_mb,
            keep_on_device=backend is not None,
            transform_mode=transform_mode,
            post_interpolation=post_interpolation,
            temporal_halo=temporal_halo,
            scratch_array_count=scratch_array_count,
            include_masked_before_rotation=True,
        )
        observer = (
            segment_observer_factory(name, topology)
            if segment_observer_factory is not None
            else None
        )
        Logger.log(f"Streaming {name} segments into profile measurement.")
        measurement_started = perf_counter()
        results[name] = _measure_segment_profiles_from_prepared(
            signal_map,
            topology,
            segments,
            settings,
            vessel_name=name,
            retain_segment_maps=retain_segment_maps,
            compute_transverse_profiles=compute_transverse_profiles,
            compute_longitudinal_profiles=compute_longitudinal_profiles,
            segment_observer=observer,
            transverse_mask_dilation_pixels=_dilation_pixels(
                transverse_mask_dilation_pixels,
                name,
            ),
            map_allocator=map_allocator,
        )
        Logger.log_perf(
            f"stage={name}_segment_profile_measurement "
            f"duration={perf_counter() - measurement_started:.3f}s"
        )
    return results


def _measure_segment_profiles_from_prepared(
    signal_map,
    prepared_topology: SegmentSamplingPlan,
    prepared_segments,
    settings: SegmentMeasurementSettings,
    *,
    vessel_name: str,
    retain_segment_maps: bool,
    compute_transverse_profiles: bool,
    compute_longitudinal_profiles: bool,
    segment_observer: SegmentObserver | None,
    transverse_mask_dilation_pixels: int,
    map_allocator=None,
) -> SegmentMeasurements:
    geometry = prepared_topology.native
    frame_count = int(signal_map.shape[0])
    interpolated_side = int(prepared_topology.interpolated_masks.shape[-1])
    accumulator = SegmentProfileAccumulator(
        prepared_topology,
        frame_count=frame_count,
        retain_segment_maps=retain_segment_maps,
        compute_transverse_profiles=compute_transverse_profiles,
        compute_longitudinal_profiles=compute_longitudinal_profiles,
        map_allocator=map_allocator,
    )

    observer_seconds = accumulation_seconds = 0.0
    for segment in prepared_segments:
        index = (segment.ring_index, segment.branch_index)
        rotated = segment.rotated
        rotated_mask = prepared_topology.rotated_masks[index]
        profile_mask = rotated_mask
        if compute_transverse_profiles or segment_observer is not None:
            profile_mask = dilate_segment_masks(
                rotated_mask,
                iterations=transverse_mask_dilation_pixels,
                horizontal_only=True,
            )
        if segment_observer is not None:
            started = perf_counter()
            segment_observer(
                index[0],
                index[1],
                segment.frame_slice,
                rotated,
                profile_mask,
            )
            observer_seconds += perf_counter() - started
        started = perf_counter()
        accumulator.add_chunk(segment, profile_mask)
        accumulation_seconds += perf_counter() - started

    sample_spacing_mm = _interpolated_pixel_size_mm(
        settings.pixel_size_mm,
        geometry.window_side_pixels,
        interpolated_side,
    )
    started = perf_counter()
    result = accumulator.finish(
        sample_spacing_mm=sample_spacing_mm,
    )
    Logger.log_perf(
        f"stage={vessel_name}_segment_profile_consumer "
        f"observer={observer_seconds:.3f}s accumulation_with_transfers_and_storage={accumulation_seconds:.3f}s "
        f"finalize={perf_counter() - started:.3f}s"
    )
    return result


def _validate_signal_map(signal_map, vessel_mask: np.ndarray) -> None:
    if vessel_mask.ndim != 2:
        raise ValueError(
            f"vessel_mask must have shape (y, x), got {vessel_mask.shape!r}."
        )
    shape = getattr(signal_map, "shape", None)
    if shape is None or len(shape) != 3:
        raise ValueError(
            f"signal_map must have shape (frame, y, x), got {shape!r}."
        )
    if any(int(size) <= 0 for size in shape):
        raise ValueError("signal_map axes must be nonempty.")
    if tuple(shape[1:]) != tuple(vessel_mask.shape):
        raise ValueError(
            "signal_map spatial shape must match vessel_mask: "
            f"{tuple(shape[1:])!r} != {tuple(vessel_mask.shape)!r}."
        )


def _interpolated_pixel_size_mm(
    native_pixel_size_mm: float,
    native_side_pixels: int,
    interpolated_side_pixels: int,
) -> float:
    if native_side_pixels <= 0 or interpolated_side_pixels <= 0:
        return 0.0
    return float(
        native_pixel_size_mm
        * float(native_side_pixels)
        / float(interpolated_side_pixels)
    )


def _profile_worker_count(
    work_count: int,
    *,
    keep_on_device: bool,
) -> int:
    """Return the concurrency cap; chunk planning enforces the memory bound."""

    if work_count <= 1 or keep_on_device:
        return 1
    return min(work_count, cap_parallel_jobs(8))


def _dilation_pixels(value: int | Mapping[str, int], vessel_name: str) -> int:
    if isinstance(value, Mapping):
        return int(value.get(vessel_name, 0))
    return int(value)


__all__ = [
    "analyze_segment_profiles",
]
