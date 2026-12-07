"""Chunked retinal vessel-velocity estimation."""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Iterator, Mapping
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from functools import partial, singledispatch
from os import cpu_count
from time import perf_counter

import numpy as np

from calculations.topology import annulus_mask
from input_output.schema import HD_BAND_HF_PATH, HD_BAND_LF_PATH, ImageMaps
from runtime_limits import cap_parallel_jobs
from utils.logger import Logger
from velocity_calibration import (
    BAND_LF_LOW_RELATIVE_THRESHOLD,
    DEFAULT_BAND_RATIO_FREQUENCY_SCALE_HZ,
    DEFAULT_LASER_WAVELENGTH_METERS,
    DEFAULT_NUMERICAL_APERTURE,
    physical_velocity_provenance,
    validate_band_ratio_frequency_scale_hz,
)

from .background_masks import dilate_background_mask, erode_background_mask
from .models import (
    RetinalVelocityData,
    RetinalVelocityMaps,
    VesselVelocitySignals,
)

SCRATCH_FRAME_CHUNK_SIZE = 32
SECTION_INNER_RADIUS_FRAC = 0.10
SECTION_OUTER_RADIUS_FRAC = 0.35
DOPPLER_MOMENTS_METHOD = "doppler_moments"
FREQUENCY_BANDS_METHOD = "frequency_bands"
FREQUENCY_BAND_LF_PATH = f"/{HD_BAND_LF_PATH}"
FREQUENCY_BAND_HF_PATH = f"/{HD_BAND_HF_PATH}"
DEFAULT_BACKGROUND_MASK_RADIUS_PX = 2
_BAND_BACKGROUND_EROSION_RADIUS_PX = 1
INPAINTING_RADIUS = 5
_BAND_TELEA_WORKING_PEAK = 1000.0
_BACKGROUND_RANGE_TOLERANCE_FRACTION = 0.05
_MIN_PARALLEL_INPAINT_PIXELS = 512_000
_MAX_INPAINT_WORKERS = 4

VelocityVideoAllocator = Callable[[tuple[int, int, int]], np.ndarray]


@dataclass(frozen=True, slots=True)
class VelocityEstimatorInputs:
    """Validated source volumes shared by every velocity estimator."""

    method: str
    first_volume: object
    second_volume: object


@dataclass(frozen=True, slots=True)
class DopplerMomentsEstimatorInputs(VelocityEstimatorInputs):
    """Moment volumes used by the Doppler-moments estimator."""


@dataclass(frozen=True, slots=True)
class FrequencyBandsEstimatorInputs(VelocityEstimatorInputs):
    """Band volumes and calibration used by the frequency-band estimator."""

    frequency_scale_hz: float

    @property
    def low_source_path(self) -> str:
        return getattr(self.first_volume, "name", FREQUENCY_BAND_LF_PATH)

    @property
    def high_source_path(self) -> str:
        return getattr(self.second_volume, "name", FREQUENCY_BAND_HF_PATH)


@dataclass(frozen=True, slots=True)
class VelocityEstimatorChunk:
    """Display image, raw frequency in Hz, and diagnostics for one frame slice."""

    chunk_index: int
    chunk_count: int
    frame_slice: slice
    background_image: np.ndarray
    rms_frequency: np.ndarray
    diagnostic_counts: Mapping[str, int] = field(default_factory=dict)


@dataclass(frozen=True, slots=True)
class _BackgroundReconstruction:
    frequency_hz: np.ndarray
    repaired_frames: np.ndarray


@dataclass(frozen=True, slots=True)
class _PreparedVelocityWorkflow:
    """Method-specific operations and the pixels selected for reconstruction."""

    reconstruction_mask: np.ndarray
    reconstruct_background: Callable[[np.ndarray], _BackgroundReconstruction]
    remove_background: Callable[[np.ndarray, np.ndarray], np.ndarray]
    convert_velocity: Callable[[np.ndarray, float, float], np.ndarray]
    correction_provenance: Mapping[str, object]


@dataclass(slots=True)
class _VelocityResultAccumulator:
    """Accumulate retained maps and vessel signals across estimator chunks."""

    frame_count: int
    section_mask: np.ndarray
    artery_section: np.ndarray
    vein_section: np.ndarray
    velocity_video: np.ndarray | None
    averages: dict[str, np.ndarray]
    signals: dict[str, np.ndarray]

    @classmethod
    def create(
        cls,
        *,
        frame_count: int,
        section_mask: np.ndarray,
        artery_mask: np.ndarray,
        vein_mask: np.ndarray,
        retain_velocity_video: bool,
        velocity_video_allocator: VelocityVideoAllocator | None,
        is_band_ratio: bool,
    ) -> _VelocityResultAccumulator:
        spatial_shape = section_mask.shape
        averages = {
            name: np.zeros(spatial_shape, dtype=np.float64)
            for name in (
                "background",
                "velocity",
                "frms",
                "frms_background",
                "delta_frms",
            )
        }
        signals = {
            name: np.full(frame_count, np.nan, dtype=np.float32)
            for name in (
                "artery_velocity",
                "vein_velocity",
                "artery_frms",
                "vein_frms",
                "artery_frms_background",
                "vein_frms_background",
                "vessel_frms_background",
                "artery_delta_frms",
                "vein_delta_frms",
            )
        }
        if is_band_ratio:
            for vessel in ("artery", "vein"):
                signals[f"{vessel}_velocity_simple"] = np.full(frame_count, np.nan, dtype=np.float32)
        video_shape = (frame_count, *spatial_shape)
        video = None
        if retain_velocity_video:
            video = _allocate_velocity_video(video_shape, velocity_video_allocator)
        return cls(
            frame_count=frame_count,
            section_mask=section_mask,
            artery_section=section_mask & artery_mask,
            vein_section=section_mask & vein_mask,
            velocity_video=video,
            averages=averages,
            signals=signals,
        )

    def update(
        self,
        chunk: VelocityEstimatorChunk,
        background_frequency: np.ndarray,
        corrected_frequency: np.ndarray,
        velocity: np.ndarray,
        simple_velocity: np.ndarray | None,
    ) -> None:
        frame_slice = chunk.frame_slice
        if self.velocity_video is not None:
            self.velocity_video[frame_slice] = velocity

        self.averages["background"] += np.sum(chunk.background_image, axis=0, dtype=np.float64)
        for name, values in (
            ("velocity", velocity),
            ("frms", chunk.rms_frequency),
            ("frms_background", background_frequency),
            ("delta_frms", corrected_frequency),
        ):
            self.averages[name] += np.sum(values, axis=0, dtype=np.float64)
            self.signals[f"artery_{name}"][frame_slice] = _masked_signal(values, self.artery_section)
            self.signals[f"vein_{name}"][frame_slice] = _masked_signal(values, self.vein_section)

        self.signals["vessel_frms_background"][frame_slice] = _masked_signal(
            background_frequency,
            self.artery_section | self.vein_section,
        )
        if simple_velocity is not None:
            for vessel, mask in (("artery", self.artery_section), ("vein", self.vein_section)):
                self.signals[f"{vessel}_velocity_simple"][frame_slice] = _masked_signal(simple_velocity, mask)

    def build_result(
        self,
        *,
        background_reconstruction_mask: np.ndarray,
        provenance: Mapping[str, object],
        velocity_simple: np.ndarray | None,
        velocity_average_simple: np.ndarray | None,
    ) -> RetinalVelocityData:
        return RetinalVelocityData(
            maps=RetinalVelocityMaps(
                velocity=self.velocity_video,
                # In band mode this is the LF mean used as the display background.
                moment0_average=self._average("background"),
                velocity_average_masked=self._average("velocity"),
                frms_average=self._average("frms"),
                frms_background_average=self._average("frms_background"),
                delta_frms_average=self._average("delta_frms"),
                section_mask=self.section_mask,
                background_reconstruction_mask=background_reconstruction_mask,
                velocity_simple=velocity_simple,
                velocity_average_simple=velocity_average_simple,
            ),
            artery=self._vessel_signals("artery"),
            vein=self._vessel_signals("vein"),
            vessel_frms_background=self.signals["vessel_frms_background"],
            provenance=provenance,
        )

    def _average(self, name: str) -> np.ndarray:
        divisor = np.float64(max(self.frame_count, 1))
        return (self.averages[name] / divisor).astype(np.float32)

    def _vessel_signals(self, vessel: str) -> VesselVelocitySignals:
        return VesselVelocitySignals(
            velocity=self.signals[f"{vessel}_velocity"],
            frms=self.signals[f"{vessel}_frms"],
            frms_background=self.signals[f"{vessel}_frms_background"],
            delta_frms=self.signals[f"{vessel}_delta_frms"],
            velocity_simple=self.signals.get(f"{vessel}_velocity_simple"),
        )


def _allocate_velocity_video(shape, allocator: VelocityVideoAllocator | None) -> np.ndarray:
    video = allocator(shape) if allocator is not None else np.empty(shape, dtype=np.float32)
    if video.shape != shape or video.dtype != np.float32 or not video.flags.writeable:
        raise ValueError("Velocity video storage must be a writable float32 (frame, y, x) array.")
    return video


def resolve_velocity_estimator_inputs(
    image_maps: ImageMaps,
    *,
    velocity_estimation_method: str,
    band_ratio_frequency_scale_hz: float = (
        DEFAULT_BAND_RATIO_FREQUENCY_SCALE_HZ
    ),
) -> VelocityEstimatorInputs:
    """Resolve and validate the method-specific estimator input model."""

    method = str(velocity_estimation_method)
    match method:
        case "doppler_moments":
            first_name, first_volume = "moment0", image_maps.moment0
            second_name, second_volume = "moment2", image_maps.moment2
            missing_prefix = ""
        case "frequency_bands":
            first_volume, second_volume = image_maps.band_lf, image_maps.band_hf
            first_name = getattr(first_volume, "name", FREQUENCY_BAND_LF_PATH)
            second_name = getattr(second_volume, "name", FREQUENCY_BAND_HF_PATH)
            missing_prefix = "HoloDoppler datasets "
        case _:
            raise ValueError(
                "velocity_estimation_method must be 'doppler_moments' or "
                f"'frequency_bands', got {velocity_estimation_method!r}."
            )

    missing = [
        name
        for name, volume in (
            (first_name, first_volume),
            (second_name, second_volume),
        )
        if volume is None
    ]
    if missing:
        raise ValueError(
            f"velocity_estimation_method={method!r} requires "
            f"{missing_prefix}{', '.join(missing)}."
        )
    _validate_matching_volumes(method, first_volume, second_volume)
    if method == FREQUENCY_BANDS_METHOD:
        frequency_scale_hz = validate_band_ratio_frequency_scale_hz(
            band_ratio_frequency_scale_hz
        )
        inputs: VelocityEstimatorInputs = FrequencyBandsEstimatorInputs(
            method=method,
            first_volume=first_volume,
            second_volume=second_volume,
            frequency_scale_hz=frequency_scale_hz,
        )
        Logger.log(
            "Velocity estimator converts the HoloDoppler band ratio "
            f"{inputs.high_source_path} / {inputs.low_source_path} to RMS "
            f"frequency using {frequency_scale_hz:g} Hz per ratio unit."
        )
    else:
        inputs = DopplerMomentsEstimatorInputs(
            method=method,
            first_volume=first_volume,
            second_volume=second_volume,
        )
        Logger.log("Velocity estimator uses raw HD moments.")
    return inputs


@singledispatch
def iter_velocity_estimator_chunks(
    inputs: VelocityEstimatorInputs,
    *,
    vessel_mask: np.ndarray,
    neighborhood_mask: np.ndarray,
) -> Iterator[VelocityEstimatorChunk]:
    """Yield normalized slice calculations for a resolved estimator type."""

    raise TypeError(f"Unsupported velocity estimator inputs: {type(inputs).__name__}.")


@singledispatch
def _build_velocity_provenance(
    inputs: VelocityEstimatorInputs,
    *,
    diagnostic_counts: Mapping[str, int],
    laser_wavelength_m: float,
    numerical_aperture: float,
) -> dict[str, object]:
    """Build complete provenance for a resolved estimator type."""

    raise TypeError(f"Unsupported velocity estimator inputs: {type(inputs).__name__}.")


@_build_velocity_provenance.register
def _build_doppler_moments_provenance(
    inputs: DopplerMomentsEstimatorInputs,
    *,
    diagnostic_counts: Mapping[str, int],
    laser_wavelength_m: float,
    numerical_aperture: float,
) -> dict[str, object]:
    del diagnostic_counts
    return {
        **physical_velocity_provenance(
            velocity_estimation_method=inputs.method,
            laser_wavelength_m=laser_wavelength_m,
            numerical_aperture=numerical_aperture,
        ),
        "moment0_source_path": getattr(inputs.first_volume, "name", "/moment0"),
        "moment2_source_path": getattr(inputs.second_volume, "name", "/moment2"),
    }


@_build_velocity_provenance.register
def _build_frequency_bands_provenance(
    inputs: FrequencyBandsEstimatorInputs,
    *,
    diagnostic_counts: Mapping[str, int],
    laser_wavelength_m: float,
    numerical_aperture: float,
) -> dict[str, object]:
    quality_counts = _empty_band_quality_counts()
    quality_counts.update(diagnostic_counts)
    Logger.log(
        "Frequency-band LF quality counts: "
        f"zero={quality_counts['band_lf_zero_sample_count']}, "
        f"near_zero={quality_counts['band_lf_near_zero_sample_count']}."
    )
    return {
        **physical_velocity_provenance(
            velocity_estimation_method=inputs.method,
            band_ratio_frequency_scale_hz=inputs.frequency_scale_hz,
            laser_wavelength_m=laser_wavelength_m,
            numerical_aperture=numerical_aperture,
        ),
        "band_lf_source_path": inputs.low_source_path,
        "band_hf_source_path": inputs.high_source_path,
        "band_hf_negative_value_policy": "clamp_to_zero_before_ratio",
        "band_lf_negative_value_policy": "clamp_to_zero_before_ratio",
        "band_lf_zero_value_policy": "zero_ratio_without_division",
        **quality_counts,
    }


@iter_velocity_estimator_chunks.register
def _iter_doppler_moment_chunks(
    inputs: DopplerMomentsEstimatorInputs,
    *,
    vessel_mask: np.ndarray,
    neighborhood_mask: np.ndarray,
) -> Iterator[VelocityEstimatorChunk]:
    del vessel_mask, neighborhood_mask
    for chunk_index, chunk_count, frame_slice in _estimator_chunk_slices(inputs):
        background_image = _read_volume_chunk(inputs.first_volume, frame_slice)
        moment2_chunk = _read_volume_chunk(inputs.second_volume, frame_slice)
        mean_m0 = np.mean(
            background_image,
            axis=(-1, -2),
            keepdims=True,
            dtype=np.float32,
        )
        # Match MATLAB's max(spatial_mean(M0), eps('single')).
        mean_m0 = np.maximum(mean_m0, np.finfo(np.float32).eps)
        rms_frequency = np.sqrt(moment2_chunk / mean_m0).astype(np.float32, copy=False)
        yield VelocityEstimatorChunk(
            chunk_index=chunk_index,
            chunk_count=chunk_count,
            frame_slice=frame_slice,
            background_image=background_image,
            rms_frequency=rms_frequency,
        )


@iter_velocity_estimator_chunks.register
def _iter_frequency_band_chunks(
    inputs: FrequencyBandsEstimatorInputs,
    *,
    vessel_mask: np.ndarray,
    neighborhood_mask: np.ndarray,
) -> Iterator[VelocityEstimatorChunk]:
    for chunk_index, chunk_count, frame_slice in _estimator_chunk_slices(inputs):
        low_frequency = _read_validated_band_chunk(
            inputs.first_volume,
            frame_slice,
            inputs.low_source_path,
        )
        high_frequency = _read_validated_band_chunk(
            inputs.second_volume,
            frame_slice,
            inputs.high_source_path,
        )
        yield VelocityEstimatorChunk(
            chunk_index=chunk_index,
            chunk_count=chunk_count,
            frame_slice=frame_slice,
            background_image=low_frequency,
            rms_frequency=_band_ratio_to_frequency(
                _safe_band_ratio(
                    high_frequency,
                    low_frequency,
                    frame_slice=frame_slice,
                ),
                frequency_scale_hz=inputs.frequency_scale_hz,
                frame_slice=frame_slice,
            ),
            diagnostic_counts=_band_quality_counts_for_chunk(
                low_frequency,
                vessel_mask=vessel_mask,
                neighborhood_mask=neighborhood_mask,
            ),
        )


def _estimator_chunk_slices(
    inputs: VelocityEstimatorInputs,
) -> Iterator[tuple[int, int, slice]]:
    frame_count = int(inputs.first_volume.shape[0])
    chunk_count = max(
        1,
        (frame_count + SCRATCH_FRAME_CHUNK_SIZE - 1) // SCRATCH_FRAME_CHUNK_SIZE,
    )
    for chunk_index, start in enumerate(
        range(0, frame_count, SCRATCH_FRAME_CHUNK_SIZE),
        start=1,
    ):
        yield (
            chunk_index,
            chunk_count,
            slice(start, min(start + SCRATCH_FRAME_CHUNK_SIZE, frame_count)),
        )


def _doppler_frequency_to_velocity_mm_s(
    frequency_hz,
    laser_wavelength_m: float = DEFAULT_LASER_WAVELENGTH_METERS,
    numerical_aperture: float = DEFAULT_NUMERICAL_APERTURE,
) -> np.ndarray:
    """Apply v = 2 * wavelength * Doppler frequency / NA and return mm/s."""
    frequency_hz = np.asarray(frequency_hz, dtype=np.float32)
    return (
        np.float32(2e3)
        * laser_wavelength_m
        * frequency_hz
        / numerical_aperture
    ).astype(np.float32, copy=False)


@singledispatch
def _prepare_velocity_workflow(
    inputs: VelocityEstimatorInputs,
    *,
    dilated_background_mask: np.ndarray,
    dilation_radius: int,
) -> _PreparedVelocityWorkflow:
    """Prepare the background region and select the operations for a method."""

    raise TypeError(f"Unsupported velocity estimator inputs: {type(inputs).__name__}.")


@_prepare_velocity_workflow.register
def _prepare_doppler_moments_workflow(
    inputs: DopplerMomentsEstimatorInputs,
    *,
    dilated_background_mask: np.ndarray,
    dilation_radius: int,
) -> _PreparedVelocityWorkflow:
    _log_telea_mask(dilated_background_mask, mask_geometry=f"{dilation_radius} px dilation")
    return _PreparedVelocityWorkflow(
        reconstruction_mask=dilated_background_mask,
        reconstruct_background=partial(_reconstruct_background, mask=dilated_background_mask),
        remove_background=_signed_rms_difference,
        convert_velocity=_doppler_frequency_to_velocity_mm_s,
        correction_provenance=_telea_provenance(operation="dilation", radius=dilation_radius),
    )


@_prepare_velocity_workflow.register
def _prepare_frequency_bands_workflow(
    inputs: FrequencyBandsEstimatorInputs,
    *,
    dilated_background_mask: np.ndarray,
    dilation_radius: int,
) -> _PreparedVelocityWorkflow:
    erosion_radius = min(dilation_radius, _BAND_BACKGROUND_EROSION_RADIUS_PX)
    mask = erode_background_mask(dilated_background_mask, erosion_radius)
    _log_telea_mask(
        mask, mask_geometry=f"{dilation_radius} px dilation and {erosion_radius} px erosion",
    )
    return _PreparedVelocityWorkflow(
        reconstruction_mask=mask,
        reconstruct_background=partial(
            _reconstruct_background, mask=mask, telea_working_peak=_BAND_TELEA_WORKING_PEAK,
        ),
        remove_background=_signed_rms_difference,
        convert_velocity=_doppler_frequency_to_velocity_mm_s,
        correction_provenance={
            **_telea_provenance(operation="erosion", radius=erosion_radius),
            "velocity_background_mask_dilation_radius_px": dilation_radius,
            "velocity_inpainting_working_peak": _BAND_TELEA_WORKING_PEAK,
        },
    )


def _log_telea_mask(mask: np.ndarray, *, mask_geometry: str) -> None:
    Logger.log(
        f"Velocity background inpainting uses OpenCV Telea on {np.count_nonzero(mask)} pixels "
        f"after {mask_geometry}."
    )


def _telea_provenance(*, operation: str, radius: int) -> dict[str, object]:
    return {
        "velocity_inpainting_method": "telea",
        "velocity_inpainting_radius": INPAINTING_RADIUS,
        "velocity_background_mask_operation": operation,
        "velocity_background_mask_radius_px": radius,
    }


def estimate_retinal_velocity(
    *,
    image_maps: ImageMaps,
    artery_mask,
    vein_mask,
    optic_disc_center,
    local_background_dist: int = DEFAULT_BACKGROUND_MASK_RADIUS_PX,
    velocity_estimation_method: str = DOPPLER_MOMENTS_METHOD,
    background_mask=None,
    section_inner_radius_frac: float = SECTION_INNER_RADIUS_FRAC,
    section_outer_radius_frac: float = SECTION_OUTER_RADIUS_FRAC,
    laser_wavelength: float = DEFAULT_LASER_WAVELENGTH_METERS,
    numerical_aperture: float = DEFAULT_NUMERICAL_APERTURE,
    band_ratio_frequency_scale_hz: float = DEFAULT_BAND_RATIO_FREQUENCY_SCALE_HZ,
    retain_velocity_video: bool = True,
    velocity_video_allocator: VelocityVideoAllocator | None = None,
    retain_simple_velocity_video: bool = False,
) -> RetinalVelocityData:
    """Estimate velocity in chunks using ``local_background_dist`` as the dilation radius."""

    inputs = resolve_velocity_estimator_inputs(
        image_maps,
        velocity_estimation_method=velocity_estimation_method,
        band_ratio_frequency_scale_hz=band_ratio_frequency_scale_hz,
    )
    frame_count, height, width = map(int, inputs.first_volume.shape)
    spatial_shape = (height, width)
    artery, vein, background_exclusion = _velocity_masks(
        artery_mask, vein_mask, background_mask, spatial_shape,
    )
    dilation_radius = int(local_background_dist)
    dilated_background_mask = dilate_background_mask(background_exclusion, dilation_radius)

    Logger.log(
        f"Velocity estimator uses {SCRATCH_FRAME_CHUNK_SIZE}-frame chunks "
        "and summary-only frequency intermediates."
    )
    workflow = _prepare_velocity_workflow(
        inputs,
        dilated_background_mask=dilated_background_mask,
        dilation_radius=dilation_radius,
    )
    section_mask = annulus_mask(
        spatial_shape,
        optic_disc_center,
        section_inner_radius_frac,
        section_outer_radius_frac,
    )
    is_band_ratio = isinstance(inputs, FrequencyBandsEstimatorInputs)
    accumulator = _VelocityResultAccumulator.create(
        frame_count=frame_count,
        section_mask=section_mask,
        artery_mask=artery,
        vein_mask=vein,
        retain_velocity_video=retain_velocity_video,
        velocity_video_allocator=velocity_video_allocator,
        is_band_ratio=is_band_ratio,
    )
    simple_video = None
    if is_band_ratio and retain_simple_velocity_video:
        simple_video = _allocate_velocity_video((frame_count, height, width), velocity_video_allocator)

    diagnostic_counts: Counter[str] = Counter()
    repaired_frames = np.zeros(frame_count, dtype=bool)
    estimation_started = perf_counter()
    chunks = iter_velocity_estimator_chunks(
        inputs, vessel_mask=artery | vein, neighborhood_mask=~workflow.reconstruction_mask,
    )
    for chunk in chunks:
        frequency_hz = chunk.rms_frequency
        background = workflow.reconstruct_background(frequency_hz)
        corrected_hz = workflow.remove_background(frequency_hz, background.frequency_hz)
        velocity = workflow.convert_velocity(corrected_hz, laser_wavelength, numerical_aperture)
        simple_velocity = None
        if is_band_ratio:
            simple_velocity = workflow.convert_velocity(
                frequency_hz - background.frequency_hz, laser_wavelength, numerical_aperture,
            )
            if simple_video is not None:
                simple_video[chunk.frame_slice] = simple_velocity
        accumulator.update(chunk, background.frequency_hz, corrected_hz, velocity, simple_velocity)
        repaired_frames[chunk.frame_slice] = background.repaired_frames
        diagnostic_counts.update(chunk.diagnostic_counts)

        if chunk.chunk_index == chunk.chunk_count or chunk.chunk_index % 10 == 0:
            Logger.log(
                f"Velocity estimation completed chunk {chunk.chunk_index}/{chunk.chunk_count} "
                f"({chunk.frame_slice.stop}/{frame_count} frames)."
            )

    Logger.log_perf(
        f"pipeline=velocity variant=shared stage=estimation "
        f"duration={perf_counter() - estimation_started:.3f}s"
    )
    repaired_indices = np.flatnonzero(repaired_frames)
    if repaired_indices.size:
        indices = ", ".join(map(str, repaired_indices))
        Logger.log_debug(
            f"{inputs.method}: repaired background reconstruction in "
            f"{repaired_indices.size}/{frame_count} frames (zero-based indices {indices})."
        )

    provenance = _build_velocity_provenance(
        inputs,
        diagnostic_counts=diagnostic_counts,
        laser_wavelength_m=laser_wavelength,
        numerical_aperture=numerical_aperture,
    )
    provenance.update(workflow.correction_provenance)
    simple_average = None
    if is_band_ratio:
        # Linearity lets the comparison map reuse the unrounded frequency sums.
        summed_delta = accumulator.averages["frms"] - accumulator.averages["frms_background"]
        simple_average = workflow.convert_velocity(
            summed_delta / max(frame_count, 1), laser_wavelength, numerical_aperture,
        )
    return accumulator.build_result(
        background_reconstruction_mask=workflow.reconstruction_mask,
        provenance=provenance,
        velocity_simple=simple_video,
        velocity_average_simple=simple_average,
    )


def _velocity_masks(artery_mask, vein_mask, background_mask, spatial_shape):
    artery = np.asarray(artery_mask, dtype=bool)
    vein = np.asarray(vein_mask, dtype=bool)
    background = None if background_mask is None else np.asarray(background_mask, dtype=bool)
    if (
        artery.shape != spatial_shape
        or vein.shape != spatial_shape
        or (background is not None and background.shape != spatial_shape)
    ):
        raise ValueError(
            "Velocity masks must match the active HoloDoppler estimator "
            f"spatial shape {spatial_shape}."
        )
    return artery, vein, artery | vein if background is None else background


def _validate_matching_volumes(method: str, first_volume, second_volume) -> None:
    if method == DOPPLER_MOMENTS_METHOD:
        first_name, second_name = "moment0", "moment2"
    else:
        first_name = getattr(first_volume, "name", FREQUENCY_BAND_LF_PATH)
        second_name = getattr(second_volume, "name", FREQUENCY_BAND_HF_PATH)
    for name, volume in (
        (first_name, first_volume),
        (second_name, second_volume),
    ):
        shape = tuple(int(size) for size in getattr(volume, "shape", ()))
        if len(shape) != 3:
            raise ValueError(
                f"{name} must be a 3-D (frame, y, x) dataset, got shape {shape}."
            )
        dtype = getattr(volume, "dtype", None)
        if dtype is None or not np.issubdtype(np.dtype(dtype), np.number):
            raise TypeError(f"{name} must be numeric, got dtype {dtype}.")
    if tuple(first_volume.shape) != tuple(second_volume.shape):
        raise ValueError(
            f"{first_name} and {second_name} must have identical "
            f"(frame, y, x) shapes, got {first_volume.shape} and "
            f"{second_volume.shape}."
        )


def _read_volume_chunk(volume, frame_slice: slice) -> np.ndarray:
    return np.asarray(volume[frame_slice], dtype=np.float32)


def _read_validated_band_chunk(
    volume,
    frame_slice: slice,
    dataset_path: str,
) -> np.ndarray:
    values = _read_volume_chunk(volume, frame_slice)
    if not np.all(np.isfinite(values)):
        raise ValueError(
            f"HoloDoppler frequency-band dataset {dataset_path} contains "
            f"non-finite values in frames {frame_slice.start}:{frame_slice.stop}."
        )
    if np.any(values < 0.0):
        Logger.log_warning(
            f"HoloDoppler frequency-band dataset {dataset_path} contains "
            f"negative values in frames {frame_slice.start}:{frame_slice.stop}; "
            "replacing negative samples with 0."
        )
        values = np.maximum(values, np.float32(0.0))
    return values


def _safe_band_ratio(
    high_frequency: np.ndarray,
    low_frequency: np.ndarray,
    *,
    frame_slice: slice,
) -> np.ndarray:
    """Return max(HF, 0)/LF, mapping nonpositive LF to zero without division."""

    high64 = np.maximum(np.asarray(high_frequency, dtype=np.float64), 0.0)
    low64 = np.asarray(low_frequency, dtype=np.float64)
    ratio64 = np.divide(
        high64,
        low64,
        out=np.zeros_like(high64),
        where=low64 > 0.0,
    )
    float32_limit = np.finfo(np.float32).max
    if not np.all(np.isfinite(ratio64)) or np.any(ratio64 > float32_limit):
        raise ValueError(
            "The HoloDoppler HF/LF ratio is outside the finite float32 "
            f"range in frames {frame_slice.start}:{frame_slice.stop}; no "
            "infinite RMS-frequency estimate was produced."
        )
    return ratio64.astype(np.float32, copy=False)


def _band_ratio_to_frequency(
    ratio: np.ndarray,
    *,
    frequency_scale_hz: float,
    frame_slice: slice,
) -> np.ndarray:
    """Convert the dimensionless HF/LF ratio to an RMS frequency in Hz."""

    frequency64 = np.asarray(ratio, dtype=np.float64) * frequency_scale_hz
    float32_limit = np.finfo(np.float32).max
    if not np.all(np.isfinite(frequency64)) or np.any(
        frequency64 > float32_limit
    ):
        raise ValueError(
            "The calibrated HoloDoppler band-ratio frequency is outside the "
            "finite float32 range in frames "
            f"{frame_slice.start}:{frame_slice.stop}."
        )
    return frequency64.astype(np.float32, copy=False)


def _empty_band_quality_counts() -> dict[str, int | float]:
    return {
        "band_lf_low_relative_threshold": BAND_LF_LOW_RELATIVE_THRESHOLD,
        "band_lf_zero_sample_count": 0,
        "band_lf_near_zero_sample_count": 0,
        "band_lf_vessel_zero_sample_count": 0,
        "band_lf_vessel_near_zero_sample_count": 0,
        "band_lf_neighborhood_zero_sample_count": 0,
        "band_lf_neighborhood_near_zero_sample_count": 0,
    }


def _update_band_quality_counts(
    counts: dict[str, int | float],
    low_frequency: np.ndarray,
    *,
    vessel_mask: np.ndarray,
    neighborhood_mask: np.ndarray,
) -> None:
    """Accumulate zero and frame-relative near-zero LF quality counts."""

    low = np.asarray(low_frequency, dtype=np.float32)
    zero = low == 0.0
    frame_max = np.max(low, axis=(-1, -2), keepdims=True)
    near_zero = (
        (low > 0.0)
        & (low <= frame_max * np.float32(BAND_LF_LOW_RELATIVE_THRESHOLD))
    )
    vessel = np.asarray(vessel_mask, dtype=bool)[None, :, :]
    neighborhood = np.asarray(neighborhood_mask, dtype=bool)[None, :, :]
    counts["band_lf_zero_sample_count"] += int(np.count_nonzero(zero))
    counts["band_lf_near_zero_sample_count"] += int(np.count_nonzero(near_zero))
    counts["band_lf_vessel_zero_sample_count"] += int(
        np.count_nonzero(zero & vessel)
    )
    counts["band_lf_vessel_near_zero_sample_count"] += int(
        np.count_nonzero(near_zero & vessel)
    )
    counts["band_lf_neighborhood_zero_sample_count"] += int(
        np.count_nonzero(zero & neighborhood)
    )
    counts["band_lf_neighborhood_near_zero_sample_count"] += int(
        np.count_nonzero(near_zero & neighborhood)
    )


def _band_quality_counts_for_chunk(
    low_frequency: np.ndarray,
    *,
    vessel_mask: np.ndarray,
    neighborhood_mask: np.ndarray,
) -> dict[str, int]:
    counts = _empty_band_quality_counts()
    _update_band_quality_counts(
        counts,
        low_frequency,
        vessel_mask=vessel_mask,
        neighborhood_mask=neighborhood_mask,
    )
    return {
        name: int(value)
        for name, value in counts.items()
        if name.endswith("_count")
    }


def _reconstruct_background(
    frames: np.ndarray,
    mask: np.ndarray,
    *,
    telea_working_peak: float | None = None,
) -> _BackgroundReconstruction:
    """Reconstruct the background and record frames with repaired pixels."""
    source = np.asarray(frames, dtype=np.float32)
    mask = np.asarray(mask, dtype=bool)
    if source.ndim != 3 or mask.shape != source.shape[1:]:
        raise ValueError("Inpainting requires (frame, y, x) data and a matching 2-D mask.")
    if not np.any(mask) or source.shape[0] == 0:
        return _BackgroundReconstruction(source.copy(), np.zeros(source.shape[0], dtype=bool))
    if np.all(mask):
        raise ValueError("Background inpainting requires a finite unmasked pixel per frame.")

    measured = np.isfinite(source)
    measured[:, mask] = False
    spatial_axes = (-1, -2)
    lower = source.min(axis=spatial_axes, where=measured, initial=np.inf)
    upper = source.max(axis=spatial_axes, where=measured, initial=-np.inf)
    if not np.all(np.isfinite(lower)):
        raise ValueError("Background inpainting requires a finite unmasked pixel per frame.")

    measured_peak = np.maximum(np.abs(lower), np.abs(upper)).astype(np.float64)
    if telea_working_peak is None:
        inpainted = _telea_inpaint_frames(source, mask)
    else:
        inpainted = _telea_inpaint_at_working_scale(source, mask, measured_peak, telea_working_peak)
    filled = inpainted[:, mask]
    tolerance = _BACKGROUND_RANGE_TOLERANCE_FRACTION * measured_peak
    repair = ~np.isfinite(inpainted)
    repair[:, mask] |= (filled < (lower - tolerance)[:, None]) | (
        filled > (upper + tolerance)[:, None]
    )
    repaired_frames = np.any(repair, axis=spatial_axes)
    if not np.any(repaired_frames):
        return _BackgroundReconstruction(inpainted, repaired_frames)

    fallback = np.mean(
        source[repaired_frames],
        where=measured[repaired_frames],
        axis=spatial_axes,
        dtype=np.float64,
    ).astype(np.float32)
    affected = inpainted[repaired_frames]
    bounded = np.clip(
        np.where(np.isfinite(affected), affected, fallback[:, None, None]),
        lower[repaired_frames, None, None],
        upper[repaired_frames, None, None],
    )
    inpainted[repaired_frames] = np.where(repair[repaired_frames], bounded, affected)
    return _BackgroundReconstruction(inpainted, repaired_frames)


def _telea_inpaint_at_working_scale(
    source: np.ndarray, mask: np.ndarray, measured_peak: np.ndarray, working_peak: float,
) -> np.ndarray:
    """Reduce Telea's additive gradient correction relative to small input values."""

    scale = np.divide(
        working_peak, measured_peak, out=np.ones_like(measured_peak), where=measured_peak > 0,
    )
    working = np.zeros_like(source)
    np.multiply(source, scale[:, None, None], where=~mask, out=working)
    filled = _telea_inpaint_frames(working, mask)[:, mask]
    result = source.copy()
    with np.errstate(over="ignore"):
        result[:, mask] = filled / scale[:, None]
    return result


def _telea_inpaint_frames(source: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Apply OpenCV Telea to each frame independently."""

    try:
        import cv2
    except ModuleNotFoundError as exc:
        raise ImportError("Velocity background inpainting requires OpenCV (opencv-python).") from exc
    cv_mask = np.ascontiguousarray(mask, dtype=np.uint8)

    def inpaint_frame(frame):
        return cv2.inpaint(
            np.ascontiguousarray(np.where(mask, 0.0, frame), dtype=np.float32),
            cv_mask,
            INPAINTING_RADIUS,
            cv2.INPAINT_TELEA,
        )

    workers = cap_parallel_jobs(min(_MAX_INPAINT_WORKERS, cpu_count() or 1, source.shape[0]))
    if workers > 1 and source.size >= _MIN_PARALLEL_INPAINT_PIXELS:
        # The input HDF5 slice has already been read. Only independent OpenCV
        # frame work runs in threads, and map() preserves frame order.
        with ThreadPoolExecutor(max_workers=workers) as executor:
            return np.stack(list(executor.map(inpaint_frame, source)))
    return np.stack([inpaint_frame(frame) for frame in source])


def _signed_rms_difference(
    f_rms: np.ndarray,
    f_rms_background: np.ndarray,
) -> np.ndarray:
    """Return signed root-square difference without float32 square overflow.
    Reason: Encountered overflow.
    """
    foreground64 = np.asarray(f_rms, dtype=np.float64)
    background64 = np.asarray(f_rms_background, dtype=np.float64)
    with np.errstate(invalid="ignore"):
        difference64 = np.square(foreground64) - np.square(background64)
        delta64 = np.sign(difference64) * np.sqrt(np.abs(difference64))
    return delta64.astype(np.float32, copy=False)


def _masked_signal(velocity_map: np.ndarray, mask: np.ndarray) -> np.ndarray:
    selected = velocity_map[:, np.asarray(mask, dtype=bool)]
    if not np.any(np.isfinite(selected)):
        return np.full((velocity_map.shape[0],), np.nan, dtype=np.float32)
    return np.nanmean(selected, axis=1, dtype=np.float64).astype(
        np.float32,
        copy=False,
    )
