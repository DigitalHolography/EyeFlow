"""Reusable spatial sampling plans and sampled segment chunk contracts."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field
from hashlib import blake2b
from typing import NamedTuple

import numpy as np

from calculations.topology.segments import SegmentTopology


@dataclass(frozen=True)
class SegmentSamplingPlan:
    """Native topology, spatial orientations, and masks ready for sampling.

    Centerline orientations can be refined using a reference signal map.
    The plan contains spatial geometry; temporal execution options belong to
    the streaming functions.
    """

    native: SegmentTopology
    rotation_degrees: np.ndarray
    interpolated_masks: np.ndarray
    rotated_masks: np.ndarray
    _spatial_fingerprint: bytes | None = field(default=None, init=False, repr=False, compare=False)

    def _spatial_arrays(self):
        native = self.native
        return (
            native.labels, native.branch_ids, native.centerline, native.annulus_masks,
            native.segment_masks, native.segment_centers_xy, native.window_bounds_xyxy,
            native.optic_disc_mask, native.delta_radius, self.rotation_degrees,
            self.interpolated_masks, self.rotated_masks,
        )

    def freeze_spatial_fingerprint(self) -> None:
        """Seal the finalized arrays and retain their identity in managed snapshots."""
        if self._spatial_fingerprint is None:
            for array in self._spatial_arrays():
                if array is not None:
                    array.setflags(write=False)
            object.__setattr__(self, "_spatial_fingerprint", self.spatial_fingerprint())

    def spatial_fingerprint(self) -> bytes:
        """Identify the plan's spatial arrays, hashing mutable plans on demand."""
        if self._spatial_fingerprint is not None:
            return self._spatial_fingerprint
        digest = blake2b(digest_size=32)
        for array in self._spatial_arrays():
            if array is None:
                digest.update(b"None")
                continue
            values = np.ascontiguousarray(array)
            digest.update(repr((values.shape, values.dtype.str)).encode("ascii"))
            digest.update(values.view(np.uint8))
        return digest.digest()

    @property
    def segment_shape(self) -> tuple[int, int]:
        return self.native.segment_shape

    @property
    def profile_side_pixels(self) -> int:
        return int(self.rotated_masks.shape[-1])

    @property
    def valid_segments(self) -> np.ndarray:
        """Segments with both native geometry and a resolved rotation."""

        return self.native.valid_segments & np.isfinite(self.rotation_degrees)

    def valid_indexes(self) -> np.ndarray:
        """Return valid ``(ring, branch)`` indexes in stable row-major order."""

        return np.argwhere(self.valid_segments).astype(np.int32, copy=False)

    def is_aligned_with(self, other: SegmentSamplingPlan) -> bool:
        """Return whether two prepared objects describe the same segment grid."""

        if self is other:
            return True
        if not isinstance(other, SegmentSamplingPlan):
            return False
        if (
            self.segment_shape != other.segment_shape
            or self.profile_side_pixels != other.profile_side_pixels
            or self.native.spatial_shape != other.native.spatial_shape
            or self.native.window_side_pixels != other.native.window_side_pixels
        ):
            return False
        if not np.array_equal(self.native.branch_ids, other.native.branch_ids):
            return False
        if not np.array_equal(self.native.labels, other.native.labels):
            return False
        if not np.array_equal(
            self.native.window_bounds_xyxy,
            other.native.window_bounds_xyxy,
        ):
            return False
        if not np.array_equal(self.rotated_masks, other.rotated_masks):
            return False
        return bool(
            np.allclose(
                self.native.segment_centers_xy,
                other.native.segment_centers_xy,
                equal_nan=True,
            )
            and np.allclose(
                self.rotation_degrees,
                other.rotation_degrees,
                equal_nan=True,
            )
        )


class SampledSegmentChunk(NamedTuple):
    """One bounded temporal slice of a uniformly transformed segment."""

    ring_index: int
    branch_index: int
    frame_slice: slice
    rotated: object
    rotated_masked: object | None = None


SampledSegmentChunks = Iterator[SampledSegmentChunk]
