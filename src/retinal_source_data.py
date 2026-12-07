"""Central source-data models shared across EyeFlow pipelines."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from calculations.topology import OpticDisc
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
    """Native spatial sampling exported by Holodoppler, in ``(x, y)`` order."""

    x_m: float
    y_m: float

    def __post_init__(self) -> None:
        values = np.asarray((self.x_m, self.y_m), dtype=np.float64)
        if not np.all(np.isfinite(values)) or np.any(values <= 0.0):
            raise ValueError("Holodoppler pixel pitch must contain two positive values.")
        object.__setattr__(self, "x_m", float(values[0]))
        object.__setattr__(self, "y_m", float(values[1]))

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
class HolodopplerMetadata:
    """Physical and temporal Holodoppler acquisition metadata."""

    timing: HolodopplerTiming
    pixel_pitch: PixelPitch


@dataclass(frozen=True)
class DopplerViewMetadata:
    """DopplerView alignment metadata used by EyeFlow."""

    spatial_axes_swapped_to_match_hd: bool


@dataclass(frozen=True)
class RetinalSourceData:
    """Canonical aligned source information shared by retinal pipelines."""

    image_maps: ImageMaps
    segmentation: RetinalSegmentation
    holodoppler: HolodopplerMetadata
    doppler_view: DopplerViewMetadata
    velocity_estimation_method: str = "doppler_moments"
    band_ratio_frequency_scale_hz: float = (
        DEFAULT_BAND_RATIO_FREQUENCY_SCALE_HZ
    )
