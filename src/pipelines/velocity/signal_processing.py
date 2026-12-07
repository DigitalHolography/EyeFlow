"""Signal preparation for the velocity core pipeline."""

from __future__ import annotations

import numpy as np

from calculations.blood_flow_velocity.signal_analysis.cardiac_cycle import (
    CardiacCycleAnalysis,
)
from calculations.math import butter_lowpass_filtfilt

from .models import RetinalVelocity, RetinalVelocityData, VesselVelocity, VesselVelocitySignals

DEFAULT_VELOCITY_SIGNAL_LOWPASS_HZ = 15.0


def build_velocity(
    data: RetinalVelocityData,
    cardiac_cycle: CardiacCycleAnalysis,
    cardiac_cycle_source: str,
    *,
    dt_seconds: float,
    index_base: int = 0,
    lowpass_freq_hz: float = DEFAULT_VELOCITY_SIGNAL_LOWPASS_HZ,
) -> RetinalVelocity:
    """Build the canonical typed result from an estimator output."""

    return RetinalVelocity(
        maps=data.maps,
        artery=_build_vessel_velocity(data.artery, dt_seconds, lowpass_freq_hz),
        vein=_build_vessel_velocity(data.vein, dt_seconds, lowpass_freq_hz),
        vessel_frms_background=data.vessel_frms_background,
        cardiac_cycle=cardiac_cycle,
        cardiac_cycle_source=cardiac_cycle_source,
        dt_seconds=float(dt_seconds),
        provenance=data.provenance,
        index_base=int(index_base),
    )


def _build_vessel_velocity(
    signals: VesselVelocitySignals, dt_seconds: float, lowpass_freq_hz: float,
) -> VesselVelocity:
    filtered = _filter(np.asarray(signals.velocity, dtype=np.float32), dt_seconds, lowpass_freq_hz)
    simple = signals.velocity_simple
    return VesselVelocity(
        signals=signals,
        velocity_filtered=filtered,
        velocity_simple_filtered=_filter(simple, dt_seconds, lowpass_freq_hz) if simple is not None else None,
    )


def _filter(signal, dt_seconds: float, lowpass_freq_hz: float) -> np.ndarray:
    return butter_lowpass_filtfilt(
        signal,
        dt_seconds=np.float32(dt_seconds),
        lowpass_freq_hz=np.float32(lowpass_freq_hz),
        order=4,
    )


__all__ = [
    "DEFAULT_VELOCITY_SIGNAL_LOWPASS_HZ",
    "build_velocity",
]
