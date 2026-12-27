"""Beat-resolved arterial powers and their derived, uncorrected segment channels."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol

import numpy as np
from scipy.sparse import csr_matrix


class _Video(Protocol):
    shape: tuple[int, ...]
    dtype: np.dtype

    def __getitem__(self, selection: slice) -> np.ndarray: ...


@dataclass(frozen=True)
class ArterialChannels:
    """Signals in (phase, beat, branch, radius) order and their coordinates."""

    per_beat: dict[str, np.ndarray]
    t: np.ndarray
    beat_duration_s: np.ndarray


def _segment_operator(
    masks: np.ndarray, pixels: int, weights: np.ndarray | None = None,
) -> tuple[csr_matrix, np.ndarray]:
    """Sparse pixel coverage and area per segment, allowing overlap between segments."""
    if weights is not None and (not isinstance(weights, np.ndarray) or weights.shape != masks.shape):
        raise ValueError("Inner coverage weights must match the (branch, radius) mask grid.")
    rows: list[np.ndarray] = []
    coverage: list[np.ndarray] = []
    for row, item in enumerate(masks.flat):
        indices = np.asarray(item)
        if indices.ndim != 1 or (indices.size and indices.dtype.kind not in "iu"):
            raise ValueError("Each segment must contain a vector of integer pixel indices.")
        if indices.size and (indices.min() < 0 or indices.max() >= pixels):
            raise ValueError("Segment pixel index outside the native image.")
        indices = indices.astype(np.intp, copy=False)
        if weights is None:
            rows.append(np.unique(indices))
            continue
        fractions = np.asarray(weights.flat[row])
        if fractions.shape != indices.shape or fractions.dtype.kind not in "iuf":
            raise ValueError("Each inner pixel requires one real coverage weight in index order.")
        fractions = fractions.astype(np.float64, copy=False)
        if not np.all(np.isfinite(fractions) & (fractions > 0) & (fractions <= 1)):
            raise ValueError("Inner coverage weights must be finite and in (0, 1].")
        unique, order = np.unique(indices, return_index=True)
        if unique.size != indices.size:
            raise ValueError("Weighted inner pixels must be unique within each segment.")
        rows.append(unique)
        coverage.append(fractions[order])
    indices = np.concatenate(rows)
    counts = np.asarray([row.size for row in rows])
    data = np.concatenate(coverage) if coverage else np.ones(indices.size)
    areas = np.asarray([w.sum() for w in coverage]) if coverage else counts
    operator = csr_matrix((data, indices, np.r_[0, counts.cumsum()]), shape=(len(rows), pixels))
    return operator, areas


def _means(operator: csr_matrix, areas: np.ndarray, video: np.ndarray) -> np.ndarray:
    """Mean over fixed support. Empty masks and nonfinite support stay missing."""
    total = (operator @ video.reshape(len(video), -1).T).T
    return np.divide(total, areas, out=np.full_like(total, np.nan), where=areas > 0)


def _interpolate_power(frame: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Apply EyeFlow's Telea fill to native powers before any ratio or root.

    Use the same 5-pixel radius, 1000 working peak and 5% excursion tolerance
    as the velocity pipeline's scaled fill. Missing measurements cannot seed
    interpolation. A completely unsupported frame stays missing.
    """
    import cv2

    excluded = mask | ~np.isfinite(frame)
    measured = frame[~excluded]
    if not measured.size:
        return np.full(frame.shape, np.nan)
    lower, upper = float(measured.min()), float(measured.max())
    if lower == upper:
        return np.full(frame.shape, lower)
    peak = max(abs(lower), abs(upper))
    working = np.zeros(frame.shape, dtype=np.float32)
    working[~excluded] = measured.astype(np.float64) / peak * 1000.0
    filled = cv2.inpaint(working, excluded.astype(np.uint8), 5, cv2.INPAINT_TELEA)
    power = filled.astype(np.float64) * (peak / 1000.0)
    repair = (power < lower - 0.05 * peak) | (power > upper + 0.05 * peak)
    power[repair] = np.clip(power[repair], lower, upper)
    return power


def _sample(values: np.ndarray, lo: np.ndarray, hi: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Interpolate powers without crossing missing observations at integer anchors."""
    return values[lo] * (1.0 - w) + values[hi] * w


def _ratio(numerator: np.ndarray, denominator: np.ndarray, *, sigma: bool) -> np.ndarray:
    valid = np.isfinite(numerator) & (numerator >= 0) & np.isfinite(denominator) & (denominator > 0)
    result = np.full_like(numerator, np.nan)
    with np.errstate(over="ignore"):
        np.divide(numerator, denominator, where=valid, out=result)
        if sigma:
            np.sqrt(result, out=result)
            result /= 1000.0  # HD M2 uses Hz², published spectral widths use kHz.
        result = result.astype(np.float32)
    result[~np.isfinite(result)] = np.nan
    return result


def compute_arterial_channels(
    moment0: _Video, moment2: _Video, low: _Video, high: _Video, *,
    rv_mask: np.ndarray, i_mask: np.ndarray, background_mask: np.ndarray,
    cycle_boundaries: np.ndarray, dt_seconds: float, phase_count: int = 97, chunk_frames: int = 8,
    i_weights: np.ndarray | None = None, artery_mask: np.ndarray | None = None,
) -> ArterialChannels:
    """Compute six channels from co-registered native (frame, y, x) videos.

    RV and I are (branch, radius) grids of C-order pixel index vectors. I is
    the union of both inner strips. Optional i_weights give the area fraction
    of each I pixel in the same order. Only I powers use these weighted means.
    By default I must be inside the segment's RV. A full native artery_mask
    allows the geometry builder to include arterial rim pixels left out of
    branch labels. The background mask marks pixels to fill for both regions.
    M0 and M2 share the 6–18.3 kHz band. Low and high are mean PSDs over
    3–9 and 9–18 kHz. Consecutive zero-based pulse onsets bound each beat.
    The next onset anchors interpolation and belongs to the next beat only.
    """
    shape = moment0.shape
    if len(shape) != 3 or not all(shape) or any(
        video.shape != shape or video.dtype.kind not in "iuf"
        for video in (moment0, moment2, low, high)
    ):
        raise ValueError("All four videos must be real and share a nonempty (frame, y, x) shape.")
    if not np.isfinite(dt_seconds) or dt_seconds <= 0:
        raise ValueError("dt_seconds must be finite and positive.")
    if (not isinstance(phase_count, int) or phase_count < 2 or not isinstance(chunk_frames, int)
            or isinstance(chunk_frames, bool) or chunk_frames < 1):
        raise ValueError("Require at least two phase samples and a positive integer chunk size.")
    boundaries = np.asarray(cycle_boundaries)
    if (boundaries.ndim != 1 or boundaries.dtype.kind not in "iu" or boundaries.size < 2
            or boundaries[0] < 0 or boundaries[-1] >= shape[0]
            or np.any(boundaries[1:] <= boundaries[:-1])):
        raise ValueError("Expected strictly increasing zero-based frame indices for pulse onsets.")
    mask = np.asarray(background_mask)
    if mask.shape != shape[1:] or mask.dtype.kind != "b":
        raise ValueError("Background mask must be Boolean with native (y, x) shape.")
    if rv_mask.ndim != 2 or not rv_mask.size or i_mask.shape != rv_mask.shape:
        raise ValueError("RV and I require matching nonempty (branch, radius) grids.")
    rv, rv_area = _segment_operator(rv_mask, mask.size)
    inner, inner_area = _segment_operator(i_mask, mask.size, i_weights)
    if not mask.ravel()[rv.indices].all():
        raise ValueError("Background interpolation mask must cover the arterial lumen.")
    if artery_mask is None:
        if (inner - inner.multiply(rv)).nnz:
            raise ValueError("Both inner strips must be inside their arterial segment.")
    else:
        artery = np.asarray(artery_mask)
        if artery.shape != mask.shape or artery.dtype.kind != "b":
            raise ValueError("Artery mask must be Boolean with native (y, x) shape.")
        if not (artery.ravel()[rv.indices].all() and artery.ravel()[inner.indices].all()):
            raise ValueError("Lumen and inner strips must be inside the artery mask.")
        if not mask.ravel()[inner.indices].all():
            raise ValueError("Background interpolation mask must cover both inner strips.")

    # Integer arithmetic avoids interpolating an exact sample against a NaN neighbor.
    boundaries = boundaries.astype(np.intp)
    intervals = np.diff(boundaries)
    j = np.arange(phase_count)
    offsets, remainder = np.divmod(intervals[:, None] * j, phase_count)
    left = (boundaries[:-1, None] + offsets).ravel()
    right = left + (remainder.ravel() > 0)
    weights = remainder.ravel() / phase_count
    suffixes = ("", "_bkg", "_I")
    signals = {
        name + suffix: np.empty((left.size, rv_mask.size), dtype=np.float32)
        for name in ("sigma", "R") for suffix in suffixes
    }

    # Carry just one reduced frame across chunk boundaries. Each native frame
    # is read once per video, regardless of beat length and segment count.
    previous = None
    cursor = 0
    for start in range(int(boundaries[0]), int(boundaries[-1]) + 1, chunk_frames):
        stop = min(start + chunk_frames, int(boundaries[-1]) + 1)
        selection = slice(start, stop)
        field = np.mean(moment0[selection], axis=(1, 2), dtype=np.float64)
        powers = np.empty((stop - start, 3, 3, rv_mask.size), dtype=np.float64)
        for channel, source in enumerate((moment2, low, high)):
            frames = np.asarray(source[selection])
            powers[:, channel, 0] = _means(rv, rv_area, frames)
            powers[:, channel, 2] = _means(inner, inner_area, frames)
            for index, frame in enumerate(frames):
                filled = _interpolate_power(frame, mask)
                powers[index, channel, 1] = _means(rv, rv_area, filled[None])[0]
        base = start
        if previous is not None:
            base -= 1
            field = np.r_[previous[0], field]
            powers = np.concatenate((previous[1], powers), axis=0)
        previous = field[-1], powers[-1:].copy()
        end = int(np.searchsorted(right, stop))
        while cursor < end:
            target = slice(cursor, min(cursor + phase_count, end))
            lo, hi = left[target] - base, right[target] - base
            w = weights[target, None]
            field_mean = _sample(field[:, None], lo, hi, w)
            for region, suffix in enumerate(suffixes):
                m2, pl, ph = (
                    _sample(powers[:, channel, region], lo, hi, w) for channel in range(3)
                )
                signals["sigma" + suffix][target] = _ratio(m2, field_mean, sigma=True)
                signals["R" + suffix][target] = _ratio(ph, pl, sigma=False)
            cursor = target.stop

    return ArterialChannels(
        per_beat={
            key: data.reshape(intervals.size, phase_count, *rv_mask.shape).swapaxes(0, 1)
            for key, data in signals.items()
        },
        t=j / phase_count,
        beat_duration_s=intervals * float(dt_seconds),
    )
