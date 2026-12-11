"""Read and align canonical HD/DV retinal sources."""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

import numpy as np

from app_settings import validate_velocity_estimation_method
from calculations.topology import OpticDisc
from retinal_source_data import (
    CalibratedSegmentation,
    DopplerViewMetadata,
    ImageMaps,
    PixelPitch,
    RetinalSegmentation,
    RetinalSourceData,
    VesselMasks,
)
from velocity_calibration import (
    DEFAULT_BAND_RATIO_FREQUENCY_SCALE_HZ,
    validate_band_ratio_frequency_scale_hz,
)

if TYPE_CHECKING:
    from numpy.typing import ArrayLike

    from input_output.schema.doppler_view import DopplerViewSource
    from input_output.schema.holodoppler import HolodopplerSource


def load_retinal_source_data(
    hd: HolodopplerSource,
    dv: DopplerViewSource,
    *,
    velocity_estimation_method: str = "doppler_moments",
    include_spectrograms: bool = True,
    band_ratio_frequency_scale_hz: float = (
        DEFAULT_BAND_RATIO_FREQUENCY_SCALE_HZ
    ),
) -> RetinalSourceData:
    """Load canonical sources, optionally including spectra for direct callers.

    Runtime velocity/topology consumers omit spectra; the low-frequency
    spectral pipeline validates that optional input independently.
    """

    method = validate_velocity_estimation_method(velocity_estimation_method)
    frequency_scale_hz = validate_band_ratio_frequency_scale_hz(
        band_ratio_frequency_scale_hz
    )
    if method == "frequency_bands":
        band_lf, band_hf = hd.frequency_bands()
        spatial_reference = band_lf
        image_maps = ImageMaps(
            moment0=_optional_moment(hd.moment0),
            moment2=_optional_moment(hd.moment2),
            band_lf=band_lf,
            band_hf=band_hf,
            spectograms=hd.spectrograms() if include_spectrograms else None,
        )
    else:
        spatial_reference = hd.moment0(required=True)
        image_maps = ImageMaps(
            moment0=spatial_reference,
            moment2=hd.moment2(required=True),
            spectograms=hd.spectrograms() if include_spectrograms else None,
        )
    height, width = spatial_reference.shape[-2:]
    image_shape = (int(height), int(width))
    segmentation, dv_metadata, pixel_pitch = dv.calibrated_segmentation(hd, image_shape)
    return RetinalSourceData(
        image_maps=image_maps,
        segmentation=segmentation,
        timing=hd.timing(),
        pixel_pitch=pixel_pitch,
        doppler_view=dv_metadata,
        velocity_estimation_method=method,
        band_ratio_frequency_scale_hz=frequency_scale_hz,
    )


def _read_calibrated_segmentation(
    hd: HolodopplerSource,
    dv: DopplerViewSource,
    image_shape: tuple[int, int],
) -> CalibratedSegmentation:
    """Use the disc height for calibration when DopplerView supplies usable geometry."""
    vessels, optic_disc, dv_metadata = _read_aligned_measurements(dv, image_shape)
    height_pixels = optic_disc.height if optic_disc is not None else None
    pixel_pitch = PixelPitch.from_optic_disc_height(height_pixels) or hd.pixel_pitch()

    if optic_disc is None:
        optic_disc = OpticDisc.centered_fallback(
            image_shape, pixel_pitch_mm=pixel_pitch.isotropic_mm
        )
    segmentation = RetinalSegmentation(vessels=vessels, optic_disc=optic_disc)
    return segmentation, dv_metadata, pixel_pitch


def _read_aligned_measurements(
    dv: DopplerViewSource,
    image_shape: tuple[int, int],
) -> tuple[VesselMasks, OpticDisc | None, DopplerViewMetadata]:
    """Align the vessel masks and any measured optic disc to the HD image."""
    artery_mask, axes_swapped = align_mask(
        dv.retinal_artery_mask(),
        image_shape,
        "retinal_artery_mask",
    )
    source_vein_mask = apply_mask_alignment(
        dv.retinal_vein_mask(),
        image_shape,
        "retinal_vein_mask",
        swapped=axes_swapped,
    )
    dv_image_shape = image_shape[::-1] if axes_swapped else image_shape
    disc_measurements = dv.optic_disc_measurements()
    optic_disc = OpticDisc.resolve_measurements(
        mask=disc_measurements.mask,
        center=disc_measurements.center,
        width=disc_measurements.width,
        height=disc_measurements.height,
        image_shape=dv_image_shape,
    )
    if optic_disc is not None and axes_swapped:
        optic_disc = optic_disc.transposed()
    labeled_vessels = apply_optional_mask_alignment(
        dv.retinal_labeled_vessels(),
        image_shape,
        "retinal_labeled_vessels",
        swapped=axes_swapped,
    )
    retinal_vessel_mask = apply_optional_mask_alignment(
        dv.retinal_vessel_mask(),
        image_shape,
        "retinal_vessel_segmentation_logits",
        swapped=axes_swapped,
    )
    choroid_vessel_mask = apply_optional_mask_alignment(
        dv.choroid_vessel_mask(),
        image_shape,
        "choroid_vessel_mask",
        swapped=axes_swapped,
    )
    vessels = VesselMasks(
        artery=artery_mask,
        vein=source_vein_mask,
        labeled=labeled_vessels,
        velocity_background=(artery_mask | source_vein_mask),
        retinal_vessel_mask=retinal_vessel_mask,
        choroid_vessel_mask=choroid_vessel_mask,
    )
    dv_metadata = DopplerViewMetadata(spatial_axes_swapped_to_match_hd=axes_swapped)
    return vessels, optic_disc, dv_metadata


def align_spectrogram_frame(frame: np.ndarray) -> np.ndarray:
    """Map exported HD (freq, y, x) slices to EF lower-left (freq, x, y).

    HD's spatial Y direction is inverted relative to persisted EF gaps.
    Apply that explicit flip before the axis swap; never infer orientation
    from dimensions or reuse the DV alignment flag for this volume.
    """
    frame = np.asarray(frame)
    if frame.ndim != 3:
        raise ValueError("An HD spectrogram frame must have (freq, y, x) axes.")
    return np.swapaxes(np.flip(frame, axis=-2), -2, -1)


def iter_aligned_spectrogram_frames(spectrograms):
    """Read each lazy HD spectral frame once in the canonical EF orientation."""
    for index in range(spectrograms.shape[0]):
        yield align_spectrogram_frame(spectrograms[index])


def _optional_moment(loader: Callable[[], object | None]) -> object | None:
    """Keep band velocity available when a moments input for timing is unusable."""
    try:
        return loader()
    except (KeyError, ValueError, TypeError):
        return None


def align_mask(
    array: ArrayLike,
    shape: tuple[int, int],
    name: str,
) -> tuple[np.ndarray, bool]:
    value = np.asarray(array)
    if value.shape[-2:] == shape:
        return np.asarray(value, dtype=bool), False
    if value.shape[-2:] == shape[::-1]:
        return np.asarray(np.swapaxes(value, -1, -2), dtype=bool), True
    raise ValueError(f"{name} spatial shape {value.shape[-2:]} does not match {shape}.")


def apply_mask_alignment(
    array: ArrayLike,
    shape: tuple[int, int],
    name: str,
    *,
    swapped: bool,
) -> np.ndarray:
    return np.asarray(
        apply_spatial_alignment(array, shape, name, swapped=swapped),
        dtype=bool,
    )


def apply_spatial_alignment(
    array: ArrayLike,
    shape: tuple[int, int],
    name: str,
    *,
    swapped: bool,
) -> np.ndarray:
    value = np.asarray(array)
    aligned = np.swapaxes(value, -1, -2) if swapped else value
    if aligned.shape[-2:] != shape:
        raise ValueError(
            f"{name} does not share the selected DopplerView spatial orientation; "
            f"aligned shape {aligned.shape[-2:]} does not match {shape}."
        )
    return aligned


def apply_optional_mask_alignment(
    array: ArrayLike | None,
    shape: tuple[int, int],
    name: str,
    *,
    swapped: bool,
) -> np.ndarray | None:
    if array is None:
        return None
    return apply_spatial_alignment(array, shape, name, swapped=swapped)


__all__ = [
    "align_mask",
    "align_spectrogram_frame",
    "iter_aligned_spectrogram_frames",
    "apply_mask_alignment",
    "apply_optional_mask_alignment",
    "apply_spatial_alignment",
    "load_retinal_source_data",
]
