"""Continuous filtering and beat-wise harmonic reconstruction of spectral channels."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .math import band_limit, butter_lowpass_filtfilt


@dataclass(frozen=True)
class ChannelWaveforms:
    """One signal source. Time or phase always comes first during calculation."""

    continuous: np.ndarray
    per_beat: np.ndarray
    band_limited: np.ndarray


def _filtered_beats(
    filtered: np.ndarray, boundaries: np.ndarray, phases: int, missed: np.ndarray,
) -> np.ndarray:
    """Sample the filtered channel at the same endpoint-excluded phases as raw powers."""
    # HDF5 frame indices can be unsigned. Keep interpolation offsets integral.
    boundaries = boundaries.astype(np.intp, copy=False)
    beats = np.full((phases, len(missed), *filtered.shape[1:]), np.nan, dtype=np.float32)
    samples = np.arange(phases, dtype=np.intp)
    for beat, (start, stop) in enumerate(zip(boundaries[:-1], boundaries[1:], strict=True)):
        if missed[beat]:
            continue
        offsets, remainder = np.divmod(samples * (stop - start), phases)
        left = start + offsets
        # A missing neighbour must not invalidate an exact sample.
        right = left + (remainder != 0)
        weight = (remainder / phases).reshape((phases,) + (1,) * (filtered.ndim - 1))
        beats[:, beat] = filtered[left] * (1 - weight) + filtered[right] * weight
    return beats


def _limit_beats(values: np.ndarray, harmonics: int) -> np.ndarray:
    """Limit FFT workspace to one beat, independently for each sampled segment."""
    result = np.empty_like(values)
    for beat in range(values.shape[1]):
        result[:, beat] = band_limit(
            values[:, beat], harmonics=harmonics, reconstruction="matlab_magnitude", axis=0,
        )
    return result


def channel_waveforms(
    continuous: np.ndarray, per_beat: np.ndarray, *,
    boundaries: np.ndarray, missed: np.ndarray, dt_seconds: float,
    cutoff_hz: float, harmonics: int,
) -> tuple[ChannelWaveforms, ChannelWaveforms]:
    """Preserve powers-first raw beats. Filter the completed native signal before resampling."""
    if (continuous.ndim not in (1, 3) or per_beat.shape[1:] != (len(missed), *continuous.shape[1:])
            or boundaries.shape != (len(missed) + 1,)):
        raise ValueError("Inconsistent continuous and beat-resolved channel axes.")
    if missed.any():
        per_beat = per_beat.copy()
        per_beat[:, missed] = np.nan
    filtered = butter_lowpass_filtfilt(
        continuous, dt_seconds=np.float32(dt_seconds), lowpass_freq_hz=np.float32(cutoff_hz),
        order=4, axis=0,
    )
    sampled = _filtered_beats(filtered, boundaries, per_beat.shape[0], missed)
    return (
        ChannelWaveforms(continuous, per_beat, _limit_beats(per_beat, harmonics)),
        ChannelWaveforms(filtered, sampled, _limit_beats(sampled, harmonics)),
    )
