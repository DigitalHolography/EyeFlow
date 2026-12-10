"""Geometry for optic-disc-centered retinal regions."""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import cached_property

import numpy as np


@dataclass(frozen=True)
class _AnnulusImage:
    shape: tuple[int, int]
    center: tuple[float, float]
    radius_scale_pixels: float

    @cached_property
    def radius_squared(self) -> np.ndarray:
        # Managed topology snapshots retain the frame fields and omit this grid.
        radius_sq = _normalized_radius_squared(self.shape, self.center, self.radius_scale_pixels)
        radius_sq.setflags(write=False)
        return radius_sq


@dataclass(frozen=True)
class AnnulusGeometry:
    """Radial regions used to identify and sample vessel segments."""

    inner_radius_frac: float
    outer_radius_frac: float
    ring_width_frac: float
    ring_count: int
    segment_length_frac: float | None = None
    ring_stride_frac: float | None = None
    clip_outer_radius: bool = True

    _image: _AnnulusImage | None = field(default=None, repr=False, compare=False, kw_only=True)

    @property
    def stride_frac(self) -> float:
        """Radial displacement, independently of measurement support."""
        return self.ring_width_frac if self.ring_stride_frac is None else self.ring_stride_frac

    def set_image(self, image_shape: tuple[int, int], optic_disc_center) -> None:
        """Bind the native frame and invalidate the grid when its geometry changes."""
        shape = _validated_image_shape(image_shape)
        center = _validated_center_xy(optic_disc_center)
        image = self._image
        if image is not None and image.shape == shape and image.center == center:
            return
        scale = self.radius_scale_pixels(shape)
        object.__setattr__(self, "_image", _AnnulusImage(shape, center, scale))

    def _require_image(self) -> _AnnulusImage:
        image = self._image
        if image is None:
            raise ValueError("Call set_image() to set the image shape and optic-disc center first.")
        return image

    def radius_scale_pixels(self, image_shape: tuple[int, int] | None = None) -> float:
        """Return the normalization scale for the bound or explicitly supplied shape."""
        if image_shape is None:
            return self._require_image().radius_scale_pixels
        shape = tuple(image_shape)
        image = self._image
        if image is not None and image.shape == shape:
            return image.radius_scale_pixels
        return max(image_half_diagonal(*shape), 1.0)

    def radius_squared(self) -> np.ndarray:
        """Return the bound frame's cached read-only squared distances."""
        return self._require_image().radius_squared

    def annulus_mask(
        self,
        inner_radius_frac: float,
        outer_radius_frac: float,
    ) -> np.ndarray:
        """Select pixels between the supplied radii using the shared grid."""
        return _mask_from_radius_squared(self.radius_squared(), inner_radius_frac, outer_radius_frac)

    def section_bounds(self, ring_index: int) -> tuple[float, float]:
        """Return the radial bounds used for one measured vessel segment."""
        inner = self.inner_radius_frac + ring_index * self.stride_frac
        length = self.ring_width_frac if self.segment_length_frac is None else self.segment_length_frac
        outer = inner + length
        return inner, min(self.outer_radius_frac, outer) if self.clip_outer_radius else outer

    def section_masks(self) -> np.ndarray:
        """Return the configured annuli for branch-centered sampling."""
        image = self._require_image()
        masks = np.empty((self.ring_count, *image.shape), dtype=bool)
        if self.ring_count:
            radius_sq = image.radius_squared
            for ring_index, mask in enumerate(masks):
                inner, outer = self.section_bounds(ring_index)
                mask[:] = _mask_from_radius_squared(radius_sq, inner, outer)
        return masks

    def metadata(self, image_shape) -> dict:
        """Resolved geometry in both native pixels and half-diagonal fractions."""
        scale = self.radius_scale_pixels(image_shape)
        bounds = np.asarray([self.section_bounds(i) for i in range(self.ring_count)],
                            dtype=np.float64).reshape(-1, 2)
        return {
            "annulus_size_pixels": self.ring_width_frac * scale,
            "annulus_stride_pixels": self.stride_frac * scale,
            "annulus_count": self.ring_count,
            "annulus_bounds_pixels": bounds * scale,
            "annulus_bounds_fraction": bounds,
            "annulus_radius_scale_pixels": scale,
            "annulus_radial_coordinate": "fraction_of_image_half_diagonal",
        }


def section_masks(
    image_shape: tuple[int, int],
    optic_disc_center,
    settings: AnnulusGeometry,
) -> np.ndarray:
    """Return the annuli in which branch-centered maps are sampled."""

    if settings.ring_count == 0:
        return np.empty((0, *image_shape), dtype=bool)
    settings.set_image(image_shape, optic_disc_center)
    return settings.section_masks()


def annulus_mask(
    image_shape: tuple[int, int],
    optic_disc_center,
    inner_radius_frac: float,
    outer_radius_frac: float,
) -> np.ndarray:
    """Return a circular annulus centered on the optic disc.

    Radii are fractions of the image half-diagonal, so moving the optic disc
    translates the annulus without changing its size.
    """
    radius_sq = _normalized_radius_squared(
        _validated_image_shape(image_shape), _validated_center_xy(optic_disc_center),
    )
    return _mask_from_radius_squared(radius_sq, inner_radius_frac, outer_radius_frac)


def _normalized_radius_squared(
    image_shape: tuple[int, int], optic_disc_center: tuple[float, float],
    radius_scale_pixels: float | None = None,
) -> np.ndarray:
    ny, nx = image_shape
    cx, cy = optic_disc_center
    if radius_scale_pixels is None:
        radius_scale_pixels = max(image_half_diagonal(ny, nx), 1.0)
    scale = np.float32(1.0 / radius_scale_pixels)
    y_distance = (
        np.arange(ny, dtype=np.float32)[:, None] - np.float32(cy)
    ) * scale
    x_distance = (
        np.arange(nx, dtype=np.float32)[None, :] - np.float32(cx)
    ) * scale
    return x_distance**2 + y_distance**2


def _mask_from_radius_squared(
    radius_sq: np.ndarray, inner_radius_frac: float, outer_radius_frac: float,
) -> np.ndarray:
    return (radius_sq > inner_radius_frac**2) & (radius_sq <= outer_radius_frac**2)


def section_bounds(
    settings: AnnulusGeometry,
    ring_index: int,
) -> tuple[float, float]:
    """Return the radial bounds used for one measured vessel segment."""

    return settings.section_bounds(ring_index)


def image_half_diagonal(ny: int, nx: int) -> float:
    """Return the center-independent image half-diagonal in pixels."""

    return float(np.hypot((ny - 1) / 2.0, (nx - 1) / 2.0))


def annulus_count(
    extent_pixels: float, size_pixels: float, stride_pixels: float, *, retain_all: bool = False,
) -> int:
    """Count starts before the outer limit, preserving useful clipped sections.

    ``retain_all`` keeps every positive terminal section at full sampling density.
    Otherwise suppress only an extra overlapping tail thinner than min(1 native pixel,
    5% of the size, stride). This keeps deliberately subpixel sampling useful.
    With 50% overlap, even zero-based indices are legacy annuli: retain their
    positive clipped tails even below that threshold. Non-overlapping/gapped
    configurations also retain their final partial section. A scale-aware
    float64 tolerance excludes numerically zero tails at an exact division.
    """
    tolerance = 32 * np.finfo(float).eps * max(extent_pixels, size_pixels, stride_pixels, 1.0)
    if extent_pixels <= tolerance:
        return 0
    count = max(1, int(np.ceil(extent_pixels / stride_pixels)))
    while count and extent_pixels - (count - 1) * stride_pixels <= tolerance:
        count -= 1
    if not retain_all and count and stride_pixels < size_pixels:
        remaining = extent_pixels - (count - 1) * stride_pixels
        legacy_position = (
            abs(2 * stride_pixels - size_pixels) <= tolerance and (count - 1) % 2 == 0
        )
        minimum = min(1.0, 0.05 * size_pixels, stride_pixels)
        if not legacy_position and remaining < minimum - tolerance:
            count -= 1
    return count


def _validated_image_shape(image_shape) -> tuple[int, int]:
    shape = tuple(int(size) for size in image_shape)
    if len(shape) != 2 or any(size < 1 for size in shape):
        raise ValueError(f"image_shape must contain two positive sizes, got {shape}.")
    return shape


def _validated_center_xy(center) -> tuple[float, float]:
    values = np.asarray(center, dtype=np.float64).reshape(-1)
    if values.size != 2 or not np.all(np.isfinite(values)):
        raise ValueError("optic-disc center must contain two finite (x, y) values.")
    return float(values[0]), float(values[1])
