"""Build display-ready signal and histogram inputs for pulse figures."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from pipelines.topology_core.outputs import VesselNeighborhoods


FREQUENCY_DISPLAY_SCALE = np.float32(1.0 / 1000.0)
VELOCITY_DISPLAY_SCALE = np.float32(1.0)


@dataclass(frozen=True)
class HistogramData:
    counts: np.ndarray
    vmin: float
    vmax: float
    count_max: float
    velocity_abs_max: float


def display_frequency(values) -> np.ndarray:
    return np.asarray(values, dtype=np.float32) * FREQUENCY_DISPLAY_SCALE


def display_velocity(values) -> np.ndarray:
    return np.asarray(values, dtype=np.float32) * VELOCITY_DISPLAY_SCALE


def vessel_histogram_masks(
    artery_mask: np.ndarray, vein_mask: np.ndarray, *, exclude: VesselNeighborhoods | None,
) -> tuple[np.ndarray, np.ndarray]:
    if exclude is None:
        return artery_mask, vein_mask
    return artery_mask & ~exclude.artery_inner, vein_mask & ~exclude.vein_inner


def velocity_range(video: np.ndarray, mask: np.ndarray) -> tuple[float, float] | None:
    vmin, vmax = np.inf, -np.inf
    for _, chunk in video_chunks(video):
        selected = chunk[:, mask]
        finite = selected[np.isfinite(selected)]
        if finite.size:
            vmin = min(vmin, float(np.min(finite)))
            vmax = max(vmax, float(np.max(finite)))
    return (vmin, vmax) if np.isfinite(vmin) else None


def histogram_matrix(video: np.ndarray, mask: np.ndarray, bins: int = 256) -> HistogramData:
    extent = velocity_range(video, mask)
    if extent is None:
        return HistogramData(
            np.zeros((bins, video.shape[0]), dtype=np.float32),
            0.0,
            1.0,
            1.0,
            0.0,
        )
    vmin, vmax = extent
    velocity_abs_max = max(abs(vmin), abs(vmax))
    if vmax <= vmin:
        vmax = vmin + 1.0
    counts = np.zeros((bins, video.shape[0]), dtype=np.float32)
    edges = np.linspace(vmin, vmax, bins + 1, dtype=np.float32)
    for start, chunk in video_chunks(video):
        for offset, frame in enumerate(chunk):
            counts[:, start + offset] = np.histogram(frame[mask], bins=edges)[0]
    count_max = float(np.nanmax(counts))
    return HistogramData(counts, vmin, vmax, count_max if count_max > 0 else 1.0, velocity_abs_max)


def temporal_mean_image(video) -> np.ndarray:
    """Average finite intensities across frames in native (y, x) order."""
    total = np.zeros(video.shape[1:], dtype=np.float64)
    count = np.zeros(video.shape[1:], dtype=np.int64)
    for _, chunk in video_chunks(video):
        finite = np.isfinite(chunk)
        total += np.sum(chunk, axis=0, dtype=np.float64, where=finite)
        count += np.count_nonzero(finite, axis=0)
    image = np.full(video.shape[1:], np.nan, dtype=np.float32)
    np.divide(total, count, out=image, where=count > 0)
    return image


def video_chunks(video, frame_chunk_size: int = 8):
    for start in range(0, int(video.shape[0]), frame_chunk_size):
        stop = min(start + frame_chunk_size, int(video.shape[0]))
        yield start, np.asarray(video[start:stop], dtype=np.float32)
