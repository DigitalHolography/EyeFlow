"""Holodoppler source adapter for exported HDF5 and config values."""

from __future__ import annotations

import json
import re
from collections.abc import Mapping
from functools import cached_property

from input_output.readers.nodes import is_dataset
import numpy as np

from .base import SourceFileLayout, TypedSource, scalar_from_value
from retinal_source_data import HolodopplerTiming, PixelPitch

HD_CONFIG_DIR_NAME = "json"
HD_CONFIG_FILENAME = "parameters.json"
HD_MOMENT0_PATH = "moment0"
HD_MOMENT2_PATH = "moment2"
HD_MOMENT_NAME_PATTERN = re.compile(r"moment[0-9]+")
HD_BAND_LF_PATH = "band_0_3000_9000"
HD_BAND_HF_PATH = "band_1_9000_18000"
_BAND_BOUND = r"[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?"
HD_BAND_NAME_PATTERN = re.compile(rf"band_[0-9]+_({_BAND_BOUND})_({_BAND_BOUND})")
_LEGACY_BAND_NAME = re.compile(rf"band_({_BAND_BOUND})_({_BAND_BOUND})")
_LEGACY_BAND_PAIR = ("LF_M0", "HF_M0")
HD_SPECTOGRAMS_PATH = "spectrograms"
HD_MOMENT0_PATHS = (HD_MOMENT0_PATH, "M0")
HD_MOMENT2_PATHS = (HD_MOMENT2_PATH, "M2")
HD_MOMENT0_FLAT_FIELD_PATHS = ("moment0ff", "M0FF")
HD_MOMENT_PATHS = {
    HD_MOMENT0_PATH: HD_MOMENT0_PATHS,
    "moment1": ("moment1", "M1"),
    HD_MOMENT2_PATH: HD_MOMENT2_PATHS,
    "moment0ff": HD_MOMENT0_FLAT_FIELD_PATHS,
}
HD_RGB_VIDEO_PATHS = ("color_Doppler_image", "directional_Doppler_image")
HD_OUTPUT_PASSTHROUGH_PATHS = (
    ("registration", "Meta/registration"),
    ("zernike_coefs_radians", "zernike_coefs_radians"),
)
HD_SAMPLING_FREQ_KEY = "sampling_freq"
HD_SPECTRAL_SAMPLING_FREQ_KEY = "spectral_sampling_freq_hz"
HD_SKIP_EVERY_KEY = "skip_every"
HD_BATCH_STRIDE_KEY = "batch_stride"
HD_PARAMETERS_KEY = "HD_parameters"
HD_BATCH_SIZE_KEY = "batch_size"
HD_WELCH_ENABLED_KEY = "welch_enabled"
HD_WELCH_BATCH_SIZE_KEY = "welch_batch_size"
HD_SPECTROGRAM_FREQUENCY_START_KEY = "spectrogram_frequency_start"
HD_SPECTROGRAM_FREQUENCY_END_KEY = "spectrogram_frequency_end"
HD_SPECTROGRAM_FREQUENCY_BINNING_KEY = "spectrogram_frequency_binning"

HOLODOPPLER_LAYOUT = SourceFileLayout(
    label="HD",
    companion_suffix="HD",
    h5_folder_name="h5",
    h5_filename_template="{folder}_output.h5",
    config_dir_name=HD_CONFIG_DIR_NAME,
    config_filename=HD_CONFIG_FILENAME,
)


class HolodopplerSource(TypedSource):
    """Typed access to the Holodoppler HDF5 file and sidecar config."""

    def __init__(self, reader, config=None, *, cache_parameters: bool = False) -> None:
        super().__init__(reader, config)
        self._cache_parameters = cache_parameters

    def moment(self, name: str = HD_MOMENT0_PATH, *, required: bool = False):
        """Return a lazy root moment, resolving canonical and legacy names."""
        name = str(name).replace("\\", "/").strip("/")
        if not name or "/" in name:
            raise ValueError("The HoloDoppler moment must be a root dataset name.")
        paths = HD_MOMENT_PATHS.get(name, (name,))
        return self._reader.dataset(paths, required=required, ndim=3)

    def moment0(self, *, required: bool = False):
        return self.moment(HD_MOMENT0_PATH, required=required)

    def moment2(self, *, required: bool = False):
        return self.moment(HD_MOMENT2_PATH, required=required)

    def moment0ff(self, *, required: bool = False):
        return self.moment("moment0ff", required=required)

    def image_videos(self) -> dict:
        """Find native image videos, with canonical names for legacy moments."""
        candidates = dict(HD_MOMENT_PATHS)
        for path in self._reader.keys():
            if (HD_MOMENT_NAME_PATTERN.fullmatch(path) or HD_BAND_NAME_PATTERN.fullmatch(path)
                    or path in HD_RGB_VIDEO_PATHS):
                candidates.setdefault(path, (path,))

        videos = {}
        seen = set()
        for name, paths in candidates.items():
            for path in paths:
                video = self._reader.get(path)
                if not is_dataset(video) or video.shape is None or video.dtype.kind not in "iuf":
                    continue
                if name in HD_RGB_VIDEO_PATHS:
                    valid_shape = video.ndim == 4 and video.shape[-1] == 3
                else:
                    valid_shape = video.ndim == 3
                if valid_shape and all(video.shape):
                    if video.id not in seen:
                        videos[name] = video
                        seen.add(video.id)
                    break
        return videos

    def spectrograms(self, *, required: bool = False):
        """Return lazy (time, freq, y, x) power; legacy groups are unavailable."""
        return self._reader.dataset(HD_SPECTOGRAMS_PATH, required=required, ndim=4,
                            kinds="iuf", ignore_groups=True)

    def frequency_bands(self):
        """Read the declared PSD pair or infer legacy roles from numeric bounds."""

        return self._cached_frequency_bands if self._cache_parameters else self._resolve_frequency_bands()

    @cached_property
    def _cached_frequency_bands(self):
        return self._resolve_frequency_bands()

    @staticmethod
    def _band_bounds(path: str) -> tuple[float, float]:
        match = HD_BAND_NAME_PATTERN.fullmatch(path) or _LEGACY_BAND_NAME.fullmatch(path)
        if match is None:
            raise ValueError(f"Invalid HD frequency-band path {path!r}.")
        low, high = map(float, match.groups())
        if not (0 <= low < high < np.inf):
            raise ValueError(f"Invalid HD frequency bounds in {path!r}.")
        return low, high

    def _band_paths(self) -> tuple[str, str]:
        parameters = self._parameters() or {}
        if "band_roles" in parameters:
            roles = parameters["band_roles"]
            if not isinstance(roles, Mapping) or not all(
                isinstance(roles.get(key), str) for key in ("low", "high")
            ):
                raise ValueError("HD_parameters.band_roles must name both low and high datasets.")
            low, high = roles["low"], roles["high"]
            if self._band_bounds(low) >= self._band_bounds(high):
                raise ValueError("HD_parameters.band_roles must specify distinct, ordered ranges.")
            # A selective export may lack a declared band. Never substitute another range.
            return low, high

        names = set(self._reader.keys())
        if any(name in names for name in _LEGACY_BAND_PAIR):
            # A missing partner is an error. Do not mix aliases and numeric bands.
            return _LEGACY_BAND_PAIR
        bands = []
        legacy_bands = []
        wrong_rank = None
        for path in names:
            indexed = HD_BAND_NAME_PATTERN.fullmatch(path)
            if not indexed and not _LEGACY_BAND_NAME.fullmatch(path):
                continue
            dataset = self._reader.get(path)
            if not is_dataset(dataset):
                continue
            if dataset.ndim != 3:
                wrong_rank = path
                continue
            candidates = bands if indexed else legacy_bands
            candidates.append((self._band_bounds(path), path))
        bands = sorted(bands or legacy_bands)
        if len(bands) < 2:
            if wrong_rank is not None:
                raise ValueError(f"HD /{wrong_rank} is not a 3-D frequency-band video.")
            source = str(self.filename or "<unknown HD source>")
            raise KeyError(
                "velocity_estimation_method='frequency_bands' requires at least "
                "two HoloDoppler datasets named band_<i>_<n>_<m>; "
                f"found {len(bands)} in HD source file {source!r}."
            )

        if bands[0][0] == bands[1][0] or bands[-2][0] == bands[-1][0]:
            raise ValueError("Ambiguous HD frequency-band extrema require explicit band_roles.")
        return bands[0][1], bands[-1][1]

    def _resolve_frequency_bands(self):
        low_path, high_path = self._band_paths()
        low_frequency = self._reader.dataset(low_path, required=True, ndim=3, kinds="iuf")
        high_frequency = self._reader.dataset(high_path, required=True, ndim=3, kinds="iuf")
        if tuple(low_frequency.shape) != tuple(high_frequency.shape):
            raise ValueError(
                "HoloDoppler frequency-band datasets must have identical "
                f"(frame, y, x) shapes; /{low_path} has shape "
                f"{low_frequency.shape} and /{high_path} has shape "
                f"{high_frequency.shape}."
            )
        return low_frequency, high_frequency

    def sampling_frequency_hz(self) -> float:
        """Resolve positive acquisition sampling frequency without requiring a frame stride."""
        parameters = self._parameters() or {}
        frequency = scalar_from_value(parameters.get(HD_SAMPLING_FREQ_KEY))
        if frequency is None:
            frequency = scalar_from_value(self._config.get(HD_SAMPLING_FREQ_KEY))
        if frequency is None or not np.isfinite(frequency) or frequency <= 0:
            raise ValueError("HoloDoppler sampling_freq must be a positive finite frequency in Hz.")
        return float(frequency)

    def spectral_sampling(self, camera_hz: float) -> tuple[float, dict[str, object]]:
        """Resolve the FFT sample rate without changing the inter-batch timing."""
        parameters = self._parameters() or {}
        # Use the embedded calibration as a unit. A stale sidecar must not override it.
        embedded = HD_SKIP_EVERY_KEY in parameters or HD_SPECTRAL_SAMPLING_FREQ_KEY in parameters
        metadata = parameters if embedded else self._config
        skip = metadata.get(HD_SKIP_EVERY_KEY)
        if skip is None:
            skip = 1
        if isinstance(skip, bool) or not isinstance(skip, int) or skip < 1:
            raise ValueError("HD skip_every must be null or a positive integer.")
        expected = camera_hz / skip
        attrs = {
            "camera_sampling_frequency_hz": camera_hz,
            "calibration_source": f"/{HD_PARAMETERS_KEY}" if embedded else HD_CONFIG_FILENAME,
        }
        if HD_SKIP_EVERY_KEY in metadata or HD_SPECTRAL_SAMPLING_FREQ_KEY not in metadata:
            attrs[HD_SKIP_EVERY_KEY] = skip
        if HD_SPECTRAL_SAMPLING_FREQ_KEY not in metadata:
            if HD_SKIP_EVERY_KEY not in metadata:
                attrs["calibration_source"] = "legacy_no_decimation"
            return expected, {**attrs, "calibration_method": "camera_rate_divided_by_skip_every"}

        explicit = metadata[HD_SPECTRAL_SAMPLING_FREQ_KEY]
        if (
            isinstance(explicit, bool) or not isinstance(explicit, (int, float))
            or not np.isfinite(explicit) or not 0 < explicit <= camera_hz * (1 + 1e-6)
        ):
            raise ValueError("HD spectral_sampling_freq_hz must be positive and within the camera rate.")
        if HD_SKIP_EVERY_KEY in metadata and not np.isclose(explicit, expected, rtol=1e-6, atol=0):
            raise ValueError("HD spectral_sampling_freq_hz disagrees with sampling_freq / skip_every.")
        return float(explicit), {**attrs, "calibration_method": HD_SPECTRAL_SAMPLING_FREQ_KEY}

    def timing(self) -> HolodopplerTiming:
        return self._cached_timing if self._cache_parameters else self._resolve_timing()

    @cached_property
    def _cached_timing(self) -> HolodopplerTiming:
        return self._resolve_timing()

    def _resolve_timing(self) -> HolodopplerTiming:
        parameters = self._parameters() or {}
        sampling_freq = scalar_from_value(parameters.get(HD_SAMPLING_FREQ_KEY))
        batch_stride = scalar_from_value(parameters.get(HD_BATCH_STRIDE_KEY))
        if sampling_freq is None:
            sampling_freq = scalar_from_value(self._config.get(HD_SAMPLING_FREQ_KEY))
        if batch_stride is None:
            batch_stride = scalar_from_value(self._config.get(HD_BATCH_STRIDE_KEY))
        if sampling_freq is None or batch_stride is None:
            raise KeyError("Could not resolve Holodoppler timing from HD HDF5 or config.")
        return HolodopplerTiming(float(sampling_freq), float(batch_stride))

    def spectrogram_frequency_parameters(self, bin_count: int) -> dict[str, object]:
        """Resolve the original FFT size and validate the 4-D HD export layout.

        HD averages Welch periodograms on the segment grid. Otherwise the FFT
        spans a full batch. Both paths select and bin the resulting power grid.
        """
        embedded = self._parameters() or {}
        # Read the FFT mode and segment length together, avoiding stale sidecar
        # settings when the recording itself describes its FFT geometry.
        geometry_keys = (
            HD_BATCH_SIZE_KEY, HD_WELCH_ENABLED_KEY, HD_SPECTROGRAM_FREQUENCY_START_KEY,
            HD_SPECTROGRAM_FREQUENCY_END_KEY, HD_SPECTROGRAM_FREQUENCY_BINNING_KEY,
        )
        use_embedded = any(key in embedded for key in geometry_keys)
        parameters = embedded if use_embedded else self._config
        metadata_path = f"/{HD_PARAMETERS_KEY}" if use_embedded else HD_CONFIG_FILENAME
        batch_size = scalar_from_value(parameters.get(HD_BATCH_SIZE_KEY))
        fft_source = metadata_path
        if batch_size is None:
            batch_size = scalar_from_value(self._config.get(HD_BATCH_SIZE_KEY))
            fft_source = HD_CONFIG_FILENAME
        if (
            isinstance(batch_size, (bool, np.bool_))
            or not isinstance(batch_size, (int, float, np.integer, np.floating))
            or not np.isfinite(batch_size) or batch_size < 2 or batch_size != int(batch_size)
        ):
            raise ValueError("HoloDoppler spectrogram batch_size must be an integer of at least two.")
        fft_bin_count = int(batch_size)
        fft_parameter = HD_BATCH_SIZE_KEY
        welch_enabled = parameters.get(HD_WELCH_ENABLED_KEY, False)
        if not isinstance(welch_enabled, bool):
            raise ValueError("HD welch_enabled must be a boolean.")
        if welch_enabled:
            segment = parameters.get(HD_WELCH_BATCH_SIZE_KEY)
            if (
                isinstance(segment, bool) or not isinstance(segment, int)
                or not 2 <= segment <= batch_size
            ):
                raise ValueError("HD welch_batch_size must be an integer from two through batch_size.")
            fft_bin_count = segment
            fft_parameter = HD_WELCH_BATCH_SIZE_KEY
            fft_source = metadata_path
        start = scalar_from_value(parameters.get(HD_SPECTROGRAM_FREQUENCY_START_KEY))
        end = scalar_from_value(parameters.get(HD_SPECTROGRAM_FREQUENCY_END_KEY))
        bounds_available = all(
            isinstance(value, (int, float, np.integer, np.floating))
            and not isinstance(value, (bool, np.bool_))
            and np.isfinite(value) and 0 <= value <= 0.5
            for value in (start, end)
        )
        if start is None or end is None:
            start, end = 0.0, 0.5
        elif not bounds_available or start >= end:
            raise ValueError("HD spectrogram frequency bounds must satisfy 0 <= start < end <= 0.5.")
        start, end = float(start), float(end)
        start_index, end_index = int(fft_bin_count * start), int(fft_bin_count * end)
        selected_count = end_index + max(0, fft_bin_count - (start_index + fft_bin_count // 2))
        if bin_count < 1 or selected_count == 0 or selected_count % bin_count:
            raise ValueError(
                f"HD /spectrograms has {bin_count} bins, but {fft_parameter}={fft_bin_count} "
                f"and frequency bounds ({start}, {end}) select {selected_count} FFT samples, "
                "which must divide into whole averaged bins."
            )
        binning_factor = selected_count // bin_count
        configured_binning = scalar_from_value(parameters.get(HD_SPECTROGRAM_FREQUENCY_BINNING_KEY))
        if configured_binning is not None and (
            isinstance(configured_binning, (bool, np.bool_)) or configured_binning != binning_factor
        ):
            raise ValueError(
                f"HD /spectrograms requires averaging {binning_factor} samples per bin, "
                f"inconsistent with spectrogram_frequency_binning={configured_binning}."
            )
        return {
            "fft_bin_count": fft_bin_count,
            "frequency_binning_factor": binning_factor,
            "fft_bin_count_parameter": fft_parameter,
            "fft_bin_count_source_path": fft_source,
            "frequency_selection": "HD_spectrogram_frequency_bounds",
            HD_SPECTROGRAM_FREQUENCY_START_KEY: start,
            HD_SPECTROGRAM_FREQUENCY_END_KEY: end,
            "frequency_selection_source": (
                metadata_path if bounds_available else "full_spectrum_fallback"
            ),
            "selected_fft_sample_count": selected_count,
        }

    def pixel_pitch(self) -> PixelPitch:
        """Normalize HoloDoppler's camera pitch to EyeFlow's (x, y) order."""

        return self._cached_pixel_pitch if self._cache_parameters else self._resolve_pixel_pitch()

    @cached_property
    def _cached_pixel_pitch(self) -> PixelPitch:
        return self._resolve_pixel_pitch()

    def _resolve_pixel_pitch(self) -> PixelPitch:

        parameters = self._parameters()
        if parameters is None:
            raise KeyError("Missing Holodoppler dataset 'HD_parameters'.")

        if "pixel_pitch" not in parameters:
            raise KeyError("HD_parameters does not contain 'pixel_pitch'.")
        values = np.asarray(parameters["pixel_pitch"], dtype=np.float64).reshape(-1)
        if values.size != 2:
            raise ValueError("HD_parameters['pixel_pitch'] must contain exactly two values.")
        # Legacy HD resolves both .holo and .cine camera pitches in (y, x) order.
        order = parameters.get("pixel_pitch_order", "yx")
        if order not in ("yx", "xy"):
            raise ValueError("HD_parameters.pixel_pitch_order must be 'yx' or 'xy'.")
        x, y = values[::-1] if order == "yx" else values
        return PixelPitch(x, y, hd_axis_order=parameters.get("pixel_pitch_order"))

    def _parameters(self) -> Mapping[str, object] | None:
        if self._cache_parameters and hasattr(self, "_cached_parameters"):
            return self._cached_parameters
        raw = self._reader.value(HD_PARAMETERS_KEY, default=None)
        if raw is None:
            if self._cache_parameters:
                self._cached_parameters = None
            return None
        if isinstance(raw, np.ndarray):
            if raw.size != 1:
                raise ValueError("HD_parameters must be a scalar JSON value.")
            raw = raw.reshape(()).item()
        if isinstance(raw, (bytes, np.bytes_)):
            raw = raw.decode("utf-8")
        if isinstance(raw, str):
            try:
                parameters = json.loads(raw)
            except json.JSONDecodeError as exc:
                raise ValueError("HD_parameters must contain valid JSON.") from exc
        else:
            parameters = raw
        if not isinstance(parameters, Mapping):
            raise TypeError("HD_parameters must decode to a dictionary.")
        if self._cache_parameters:
            self._cached_parameters = parameters
        return parameters

    INPUTS = {
        "metadata": lambda source: source._reader.get(HD_PARAMETERS_KEY),
        "moment0": moment0,
        "moment2": moment2,
        "moment0ff": moment0ff,
        "band_low": lambda source: source.frequency_bands()[0],
        "band_high": lambda source: source.frequency_bands()[1],
        "spectrograms": spectrograms,
        "image_videos": lambda source: tuple(source.image_videos().values()),
    }
