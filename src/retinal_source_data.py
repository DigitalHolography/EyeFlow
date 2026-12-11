"""Central source-data models shared across EyeFlow pipelines."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TypeAlias

import numpy as np

from calculations.topology import OpticDisc
from calculations.topology.optic_disc import DEFAULT_OPTIC_DISC_DIAMETER_MM
from velocity_calibration import DEFAULT_BAND_RATIO_FREQUENCY_SCALE_HZ


@dataclass(frozen=True)
class HolodopplerTiming:
    """Temporal sampling metadata exported by Holodoppler."""

    sampling_freq: float
    batch_stride: float

    @property
    def dt_seconds(self) -> float:
        return self.batch_stride / self.sampling_freq


@dataclass(frozen=True)
class PixelPitch:
    """Effective retinal spatial sampling in metres, in ``(x, y)`` order."""

    x_m: float
    y_m: float
    optic_disc_height_pixels: float | None = None

    def __post_init__(self) -> None:
        values = np.asarray((self.x_m, self.y_m), dtype=np.float64)
        if not np.all(np.isfinite(values)) or np.any(values <= 0.0):
            raise ValueError("Holodoppler pixel pitch must contain two positive values.")
        object.__setattr__(self, "x_m", float(values[0]))
        object.__setattr__(self, "y_m", float(values[1]))

    @classmethod
    def from_optic_disc_height(cls, height_pixels: float | None) -> PixelPitch | None:
        """Calibrate both axes when a measured vertical disc diameter is available."""
        if height_pixels is None:
            return None
        reference_height_m = DEFAULT_OPTIC_DISC_DIAMETER_MM * 1e-3
        pitch_m = reference_height_m / height_pixels
        return cls(x_m=pitch_m, y_m=pitch_m, optic_disc_height_pixels=height_pixels)

    @property
    def source(self) -> str:
        if self.optic_disc_height_pixels is not None:
            return "DopplerView optic-disc height"
        return "Holodoppler HD_parameters.pixel_pitch"

    @property
    def xy_m(self) -> tuple[float, float]:
        return self.x_m, self.y_m

    @property
    def isotropic_m(self) -> float:
        """Return the common pitch accepted by today's scalar consumers."""

        if not np.isclose(self.x_m, self.y_m, rtol=1e-6, atol=0.0):
            raise ValueError(
                "EyeFlow currently requires approximately equal Holodoppler "
                f"x/y pixel pitches, got {(self.x_m, self.y_m)} m."
            )
        return float(np.mean((self.x_m, self.y_m)))

    @property
    def isotropic_mm(self) -> float:
        """Return the common pitch in millimetres for profile calculations."""

        return self.isotropic_m * 1e3


@dataclass(frozen=True)
class ImageMaps:
    """Lazy HD inputs shared by velocity workflows.

    Moments and LF/HF bands use ``(frame, y, x)``. ``spectograms`` retains
    exported ``(time, freq, y, x)`` axes. Gap preprocessing flips spatial Y
    and swaps the spatial axes when reading frames into the EF lower-left
    ``(x, y)`` frame; source assembly keeps the dataset lazy and unchanged.
    """

    moment0: object | None
    moment2: object | None
    band_lf: object | None = None
    band_hf: object | None = None
    spectograms: object | None = None


@dataclass(frozen=True)
class VesselMasks:
    """Aligned DopplerView vessel masks used by retinal analysis.

    ``velocity_background`` may retain the original combined vessel support
    when a vessel is intentionally disabled for measurement. In that case,
    ``velocity_background_vein`` preserves the native vein mask separately.
    """

    artery: np.ndarray
    vein: np.ndarray
    labeled: np.ndarray | None = None
    velocity_background: np.ndarray | None = None
    retinal_vessel_mask: np.ndarray | None = None
    choroid_vessel_mask: np.ndarray | None = None
    velocity_background_vein: np.ndarray | None = None


@dataclass(frozen=True)
class OpticDiscMeasurements:
    """Uninterpreted optic-disc values exported by DopplerView."""

    mask: np.ndarray | None
    center: np.ndarray | None
    width: np.ndarray | None
    height: np.ndarray | None


@dataclass(frozen=True)
class RetinalSegmentation:
    """Aligned vessel and optic-disc segmentation."""

    vessels: VesselMasks
    optic_disc: OpticDisc


@dataclass(frozen=True)
class DopplerViewMetadata:
    """DopplerView alignment metadata used by EyeFlow."""

    spatial_axes_swapped_to_match_hd: bool


CalibratedSegmentation: TypeAlias = tuple[RetinalSegmentation, DopplerViewMetadata, PixelPitch]


@dataclass(frozen=True)
class RetinalSourceData:
    """Canonical aligned source information shared by retinal pipelines."""

    image_maps: ImageMaps
    segmentation: RetinalSegmentation
    timing: HolodopplerTiming
    pixel_pitch: PixelPitch
    doppler_view: DopplerViewMetadata
    velocity_estimation_method: str = "doppler_moments"
    band_ratio_frequency_scale_hz: float = (
        DEFAULT_BAND_RATIO_FREQUENCY_SCALE_HZ
    )
