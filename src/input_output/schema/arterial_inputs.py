"""Fixed HDR acquisition contract, independent of the velocity estimator's band pair."""

from __future__ import annotations

import re
from collections.abc import Mapping
from dataclasses import dataclass
from numbers import Real
from typing import Any

import numpy as np

from input_output.readers.nodes import is_dataset

WALL_MASK = "wall_mask"
SEGMENT_QC_UNITS = {
    "vessel_width_px": "px",
    "wall_area_fraction": "1",
    "core_area_px2": "px^2",
}
CHANNEL_UNITS = {
    "sigma": "kHz", "sigma_bkg": "kHz", "sigma_W": "kHz",
    "R": "1", "R_bkg": "1", "R_W": "1",
}
CHANNEL_METHODS = {
    name: "doppler_moments" if name.startswith("sigma") else "frequency_bands"
    for name in CHANNEL_UNITS
}
BAND_LIMITS_HZ = {
    "moment_band_hz": (6000, 18300),
    "low_band_hz": (3000, 9000),
    "high_band_hz": (9000, 18000),
}
_NUMBER = r"[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?"
_BAND = re.compile(rf"band_(?:[0-9]+_)?({_NUMBER})_({_NUMBER})")
_RANGE = re.compile(rf"moment0_range_[0-9]+_({_NUMBER})_({_NUMBER})")


@dataclass(frozen=True)
class ArterialPowers:
    """Lazy native HD datasets and their two independent sampling clocks."""

    moment0: Any
    moment2: Any
    low: Any
    high: Any
    frame_interval_s: float
    spectral_rate_hz: float
    fft_size: int

    @property
    def videos(self) -> tuple:
        return self.moment0, self.moment2, self.low, self.high


def _positive(value: object, key: str) -> float:
    if (isinstance(value, bool) or not isinstance(value, Real)
            or not np.isfinite(value) or value <= 0):
        raise ValueError(f"Arterial channels require positive, finite HD {key}.")
    return float(value)


def _clock(settings: Mapping) -> tuple[float, float, int]:
    camera = _positive(settings.get("sampling_freq"), "sampling_freq")
    stride = _positive(settings.get("batch_stride"), "batch_stride")
    if not stride.is_integer():
        raise ValueError("HD batch_stride must be an integer.")
    step = settings.get("skip_every")
    skip = 1.0 if step is None else _positive(step, "skip_every")
    if not skip.is_integer():
        raise ValueError("HD skip_every must be an integer.")
    rate = _positive(settings.get("spectral_sampling_freq_hz", camera / skip),
                     "spectral_sampling_freq_hz")
    if rate > camera or ("skip_every" in settings and not np.isclose(rate, camera / skip)):
        raise ValueError("Inconsistent HD spectral sampling rate.")
    if rate / 2 < BAND_LIMITS_HZ["moment_band_hz"][1]:
        raise ValueError("HD spectral Nyquist frequency must cover the 18.3 kHz moment band.")
    welch = settings.get("welch_enabled", False)
    if not isinstance(welch, bool):
        raise ValueError("HD welch_enabled must be a boolean.")
    size_key = "welch_batch_size" if welch else "batch_size"
    size = _positive(settings.get(size_key), size_key)
    if not size.is_integer() or size < 2:
        raise ValueError(f"Invalid HD {size_key}.")
    size = int(size)
    for name, (low, high) in BAND_LIMITS_HZ.items():
        # HD excludes upper cutoffs. The high and moment windows include
        # their last bin in this protocol. They agree on the 37 kHz/256 grid.
        if name != "low_band_hz" and (high * size / rate).is_integer():
            raise ValueError(
                f"HD excludes the bin exactly at {high} Hz required by this protocol. "
                "Use a compatible acquisition/FFT grid."
            )
        if np.ceil(low * size / rate) >= np.ceil(high * size / rate):
            raise ValueError(f"HD FFT has no bins in {low}–{high} Hz.")
    return stride / camera, rate, size


def _select(reader, names: list[str], bounds: tuple[int, int], description: str):
    if len(names) != 1:
        raise ValueError(
            f"Expected exactly one {description} video for {bounds[0]}–{bounds[1]} Hz, "
            f"found {names}. Check the HoloDoppler export."
        )
    return reader.dataset(names[0], required=True, ndim=3, kinds="iuf")


def resolve_arterial_powers(source, reader, settings: Mapping) -> ArterialPowers:
    """Resolve the actual study bands, even when other configured bands are wider."""
    dt, rate, size = _clock(settings)
    moment_band = BAND_LIMITS_HZ["moment_band_hz"]
    low_band, high_band = BAND_LIMITS_HZ["low_band_hz"], BAND_LIMITS_HZ["high_band_hz"]
    bands = {low_band: [], high_band: []}
    ranges = []
    for name in reader.keys():
        match = _BAND.fullmatch(name) or _RANGE.fullmatch(name)
        if match is None:
            continue
        limits = tuple(map(float, match.groups()))
        if limits not in (*bands, moment_band):
            continue
        node = reader.get(name)
        if not is_dataset(node) or node.ndim != 3:
            continue
        if match.re is _BAND and limits in bands:
            bands[limits].append(name)
        elif match.re is _RANGE and limits == moment_band:
            ranges.append(name)

    # The shared cardiac detector reads primary moments, even when the
    # measurement powers come from an additional exact spectral window.
    primary = source.moment0(required=True), source.moment2(required=True)
    if (settings.get("low_freq"), settings.get("high_freq")) == moment_band:
        m0, m2 = primary
    else:
        # A separate exact range can coexist with the older 6–18 kHz primary
        # moments. Keep both orders on the very same HD range index.
        m0 = _select(reader, ranges, moment_band, "moment0_range")
        m2 = reader.dataset(ranges[0].replace("moment0_", "moment2_", 1),
                            required=True, ndim=3, kinds="iuf")
    low = _select(reader, bands[low_band], low_band, "mean PSD")
    high = _select(reader, bands[high_band], high_band, "mean PSD")
    result = ArterialPowers(m0, m2, low, high, dt, rate, size)
    if not all(m0.shape) or any(
        video.shape != m0.shape or video.dtype.kind not in "iuf" for video in result.videos
    ):
        raise ValueError("Arterial channels require four nonempty real videos aligned as (frame, y, x).")
    if any(v.shape != m0.shape or v.dtype.kind not in "iuf" for v in primary):
        raise ValueError("Primary HD timing moments must be real and aligned with the study videos.")
    return result
