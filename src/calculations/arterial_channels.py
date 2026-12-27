"""Continuous and beat-resolved retinal channels for arteries and veins."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Protocol

import numpy as np
from scipy.sparse import csr_matrix, vstack

if TYPE_CHECKING:
    from .topology.arterial_masks import VesselMasks


class _Video(Protocol):
    shape: tuple[int, ...]
    dtype: np.dtype

    def __getitem__(self, selection: slice) -> np.ndarray: ...


@dataclass(frozen=True)
class VesselChannels:
    """Raw segment signals and their independently reduced global counterparts.

    Segment axes are (phase, beat, branch, radius) for per_beat and
    (frame, branch, radius) for continuous. Global arrays omit the two spatial
    axes. Each dictionary uses sigma, sigma_W, sigma_bkg, R, R_W and R_bkg.
    """

    per_beat: dict[str, np.ndarray]
    t: np.ndarray
    beat_duration_s: np.ndarray
    continuous: dict[str, np.ndarray] = field(default_factory=dict)
    global_continuous: dict[str, np.ndarray] = field(default_factory=dict)
    global_per_beat: dict[str, np.ndarray] = field(default_factory=dict)


ArterialChannels = VesselChannels


@dataclass(frozen=True)
class _Grid:
    """One vessel class's native supports, including optionally unlabelled rim pixels."""

    rv: np.ndarray
    inner: np.ndarray
    weights: np.ndarray | None
    vessel: np.ndarray | None


def _native_mask(name: str, source: np.ndarray, shape: tuple[int, ...]) -> np.ndarray:
    vessel = np.asarray(source)
    if vessel.shape != shape or vessel.dtype.kind != "b":
        raise ValueError(f"{name.capitalize()} mask must be Boolean with native (y, x) shape.")
    return vessel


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


def _union_row(operator: csr_matrix) -> tuple[csr_matrix, np.ndarray]:
    """Reduce each sampled pixel once, including its native fractional area."""
    # A pixel shared by annuli has the same coverage in each row. This is 1
    # for the lumen or the original wall_coverage value for a bilateral strip.
    pixels, first = np.unique(operator.indices, return_index=True)
    areas = operator.data[first]
    union = csr_matrix((areas, pixels, [0, pixels.size]), shape=(1, operator.shape[1]))
    return union, np.array([areas.sum()])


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
    rv_mask: np.ndarray, wall_mask: np.ndarray, background_mask: np.ndarray,
    cycle_boundaries: np.ndarray, dt_seconds: float, phase_count: int = 97, chunk_frames: int = 8,
    wall_weights: np.ndarray | None = None, artery_mask: np.ndarray | None = None,
) -> ArterialChannels:
    """Compute six channels from co-registered native (frame, y, x) videos.

    RV and W are (branch, radius) grids of C-order pixel index vectors. W is
    the union of both inner strips. Optional wall_weights give the area fraction
    of each W pixel in the same order. Only W powers use these weighted means.
    By default W must be inside the segment's RV. A full native artery_mask
    allows the geometry builder to include arterial rim pixels left out of
    branch labels. The background mask marks pixels to fill for both regions.
    M0 and M2 share the 6–18.3 kHz band. Low and high are mean PSDs over
    3–9 and 9–18 kHz. Consecutive zero-based pulse onsets bound each beat.
    The next onset anchors interpolation and belongs to the next beat only.
    This single-class entry point reads only the interval bounded by onsets
    and returns segment per_beat signals. Use compute_vessel_channels for the
    full recording and global measurements.
    """
    if artery_mask is not None:
        artery_mask = _native_mask("artery", artery_mask, moment0.shape[1:])
    return _compute_channels(
        moment0, moment2, low, high,
        {"artery": _Grid(rv_mask, wall_mask, wall_weights, artery_mask)},
        background_mask, cycle_boundaries, dt_seconds, phase_count, chunk_frames,
        full_recording=False,
    )["artery"]


def compute_vessel_channels(
    moment0: _Video, moment2: _Video, low: _Video, high: _Video, *,
    masks: Mapping[str, VesselMasks], vessel_masks: Mapping[str, np.ndarray],
    background_mask: np.ndarray, cycle_boundaries: np.ndarray, dt_seconds: float,
    phase_count: int = 97, chunk_frames: int = 8,
) -> dict[str, VesselChannels]:
    """Measure separate vessel grids on the same beat boundaries in one video pass.

    The native masks include every vessel excluded from background interpolation,
    even if no segment grid is available for that class. Only the time coordinates
    and the field and background powers are shared between the sampled grids.

    Continuous channels include every frame, including incomplete beats. Beat
    channels are evaluated after phase interpolation of the native power means.
    For each class, global lumen and background means use the union of sampled
    segment lumen pixels. Global W uses the union of bilateral strips with each
    pixel's area counted once. All means precede roots and power ratios.
    """
    if not masks or masks.keys() - vessel_masks.keys():
        raise ValueError("Each sampled vessel grid requires its own native vessel mask.")
    background = np.asarray(background_mask)
    grids: dict[str, _Grid] = {}
    for name, source in vessel_masks.items():
        vessel = _native_mask(name, source, background.shape)
        if not background[vessel].all():
            raise ValueError(f"Background interpolation mask must cover the entire {name} mask.")
        if name in masks:
            grid = masks[name]
            if grid.wall_coverage.shape != background.shape:
                raise ValueError(f"Inner coverage must match the native {name} mask.")
            grids[name] = _Grid(grid.rv, grid.wall, grid.wall_weights, vessel)
    return _compute_channels(
        moment0, moment2, low, high, grids, background, cycle_boundaries,
        dt_seconds, phase_count, chunk_frames, full_recording=True,
    )


def _compute_channels(
    moment0: _Video, moment2: _Video, low: _Video, high: _Video,
    grids: Mapping[str, _Grid], background_mask: np.ndarray, cycle_boundaries: np.ndarray,
    dt_seconds: float, phase_count: int, chunk_frames: int, *, full_recording: bool,
) -> dict[str, VesselChannels]:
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
    # Stack sparse segment rows. The number of branches and radial positions
    # can differ by vessel type, even when both sets use the same label IDs.
    lumen_rows: list[tuple[csr_matrix, np.ndarray]] = []
    wall_rows: list[tuple[csr_matrix, np.ndarray]] = []
    slices: dict[str, slice] = {}
    n_rows = 0
    for name, grid in grids.items():
        if grid.rv.ndim != 2 or not grid.rv.size or grid.inner.shape != grid.rv.shape:
            raise ValueError("RV and W require matching nonempty (branch, radius) grids.")
        rv, rv_area = _segment_operator(grid.rv, mask.size)
        inner, inner_area = _segment_operator(grid.inner, mask.size, grid.weights)
        if not mask.ravel()[rv.indices].all() or not mask.ravel()[inner.indices].all():
            raise ValueError("Background interpolation mask must cover the lumen and both inner strips.")
        if grid.vessel is None:
            if (inner - inner.multiply(rv)).nnz:
                raise ValueError("Both inner strips must be inside their arterial segment.")
        else:
            vessel = grid.vessel.ravel()
            if not (vessel[rv.indices].all() and vessel[inner.indices].all()):
                raise ValueError(f"Lumen and inner strips must be inside the {name} mask.")
        lumen_rows.append((rv, rv_area))
        wall_rows.append((inner, inner_area))
        slices[name] = slice(n_rows, n_rows + grid.rv.size)
        n_rows += grid.rv.size
        if full_recording:
            # One global row immediately follows this class's segment rows.
            lumen_rows.append(_union_row(rv))
            wall_rows.append(_union_row(inner))
            n_rows += 1

    def stack(rows: list[tuple[csr_matrix, np.ndarray]]) -> tuple[csr_matrix, np.ndarray]:
        if len(rows) == 1:
            return rows[0]
        operators, areas = zip(*rows)
        return vstack(operators, format="csr"), np.concatenate(areas)

    rv, rv_area = stack(lumen_rows)
    inner, inner_area = stack(wall_rows)

    # Integer arithmetic avoids interpolating an exact sample against a NaN neighbor.
    boundaries = boundaries.astype(np.intp)
    intervals = np.diff(boundaries)
    j = np.arange(phase_count)
    offsets, remainder = np.divmod(intervals[:, None] * j, phase_count)
    left = (boundaries[:-1, None] + offsets).ravel()
    right = left + (remainder.ravel() > 0)
    weights = remainder.ravel() / phase_count
    suffixes = ("", "_bkg", "_W")
    signals = {
        name + suffix: np.empty((left.size, n_rows), dtype=np.float32)
        for name in ("sigma", "R") for suffix in suffixes
    }

    continuous = {}
    first, last = int(boundaries[0]), int(boundaries[-1]) + 1
    if full_recording:
        first, last = 0, shape[0]
        continuous = {key: np.empty((shape[0], n_rows), dtype=np.float32) for key in signals}

    # Carry just one reduced frame across chunk boundaries. Each native frame
    # is read once per video, regardless of beat length and segment count.
    previous = None
    cursor = 0
    for start in range(first, last, chunk_frames):
        stop = min(start + chunk_frames, last)
        selection = slice(start, stop)
        field = np.mean(moment0[selection], axis=(1, 2), dtype=np.float64)
        powers = np.empty((stop - start, 3, 3, n_rows), dtype=np.float64)
        for channel, source in enumerate((moment2, low, high)):
            frames = np.asarray(source[selection])
            powers[:, channel, 0] = _means(rv, rv_area, frames)
            powers[:, channel, 2] = _means(inner, inner_area, frames)
            for index, frame in enumerate(frames):
                filled = _interpolate_power(frame, mask)
                powers[index, channel, 1] = _means(rv, rv_area, filled[None])[0]
        if full_recording:
            for region, suffix in enumerate(suffixes):
                m2, pl, ph = powers[:, :, region].swapaxes(0, 1)
                continuous["sigma" + suffix][selection] = _ratio(m2, field[:, None], sigma=True)
                continuous["R" + suffix][selection] = _ratio(ph, pl, sigma=False)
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

    phase = j / phase_count
    durations = intervals * float(dt_seconds)
    return {
        name: VesselChannels(
            per_beat={
                key: data[:, slices[name]].reshape(intervals.size, phase_count, *grid.rv.shape).swapaxes(0, 1)
                for key, data in signals.items()
            },
            t=phase,
            beat_duration_s=durations,
            continuous={
                key: data[:, slices[name]].reshape(shape[0], *grid.rv.shape)
                for key, data in continuous.items()
            },
            global_continuous={
                key: data[:, slices[name].stop] for key, data in continuous.items()
            },
            global_per_beat={
                key: data[:, slices[name].stop].reshape(intervals.size, phase_count).T
                for key, data in signals.items()
            } if full_recording else {},
        )
        for name, grid in grids.items()
    }
