"""HDF5 contract for global and segment waveforms and their sampling support."""

from __future__ import annotations

import numpy as np

from calculations.arterial_channels import VesselChannels
from calculations.topology.arterial_masks import VesselMasks, SUBPIXELS_PER_AXIS
from calculations.topology.morphology import DEFAULT_BACKGROUND_MASK_RADIUS_PX
from calculations.vessel_channel_variants import channel_waveforms
from input_output.schema import EyeFlowOutputPaths
from input_output.schema.eyeflow_output import CHANNEL_VARIANTS
from input_output.schema.arterial_inputs import (
    ArterialPowers, BAND_LIMITS_HZ, CHANNEL_METHODS, CHANNEL_UNITS, SEGMENT_QC_UNITS, WALL_MASK,
)
from input_output.schema.doppler_view import DV_ARTERY_MASK_PATH, DV_VEIN_MASK_PATH
from input_output.schema.serialization import serialize_spatial_image
from pipelines.velocity.signal_processing import DEFAULT_VELOCITY_SIGNAL_LOWPASS_HZ


def _support(masks: VesselMasks, shape: tuple[int, int]) -> dict[str, tuple]:
    """Record both sides, including pixels in one-sided segments unusable for W."""
    outputs = {}
    center_x = np.full(masks.rv.shape, np.nan, dtype=np.float32)
    center_y = center_x.copy()
    for name, grid in (("lumen", masks.rv), ("wall_left", masks.wall_left),
                       ("wall_right", masks.wall_right)):
        count = np.empty(grid.shape, dtype=np.int32)
        support = np.zeros(shape, dtype=bool)
        area = np.zeros(grid.shape, dtype=np.float64)
        for index in np.ndindex(grid.shape):
            pixels = grid[index]
            count[index] = pixels.size
            support.flat[pixels] = True
            if name != "lumen":
                area[index] = masks.wall_coverage.ravel()[pixels].sum(dtype=np.float64)
            elif pixels.size:
                y, x = np.unravel_index(pixels, shape)
                center_x[index] = x.mean()
                center_y[index] = shape[0] - 1 - y.mean()
        if name != "lumen":
            outputs[name + "_area_px2"] = area, {"dimDesc": ["k", "r"], "unit": "px^2"}
        outputs[name + "_pixel_count"] = count, {"dimDesc": ["k", "r"], "unit": "px"}
        outputs[name + "_mask"] = serialize_spatial_image(support), {
            "dimDesc": ["x", "y"], "origin": "lower_left",
            "support": "union of sampled segments in the HD frame",
        }
    outputs["wall_coverage"] = serialize_spatial_image(masks.wall_coverage), {
        "dimDesc": ["x", "y"], "origin": "lower_left", "unit": "1",
        "definition": "fraction of each native vessel pixel in the strip before side selection",
    }
    for axis, center in (("x", center_x), ("y", center_y)):
        outputs[f"segment_center_{axis}_px"] = center, {
            "dimDesc": ["k", "r"], "unit": "px", "origin": "lower_left", "index_base": 0,
        }
    if masks.qc is None:
        raise ValueError("Export requires segment geometry from build_vessel_masks.")
    definitions = {
        "vessel_width_px": (
            "median transverse width between observed native mask edges at centerline pixels, "
            "NaN with fewer than two centerline pixels or no complete chord"
        ),
        "wall_area_fraction": (
            "fractional area of sampled bilateral strips divided by native segment area "
            "including the uniquely assigned rim, NaN without bilateral support"
        ),
        "core_area_px2": (
            "fractional area retained after inward disk erosion in the native segment, "
            "before side selection"
        ),
    }
    for name, unit in SEGMENT_QC_UNITS.items():
        outputs[name] = getattr(masks.qc, name), {
            "dimDesc": ["k", "r"], "unit": unit, "definition": definitions[name],
        }
    valid = (outputs["wall_left_pixel_count"][0] > 0) & (outputs["wall_right_pixel_count"][0] > 0)
    outputs["valid_segments"] = valid, {
        "dimDesc": ["k", "r"], "definition": "bilateral inner support, independent of signal quality",
    }
    return outputs


def _signal_attrs(
    name: str, vessel: str, powers: ArterialPowers, *, scope: str, period: str, signal: str,
) -> dict[str, object]:
    """Describe the signal independently of its sibling calibrated velocity."""
    method = CHANNEL_METHODS[name]
    reference = EyeFlowOutputPaths.vessel_channels_root(method, vessel)
    sigma = method == "doppler_moments"
    inner = name.endswith("_W")
    mean = "coverage-weighted pixel means" if inner else "equal pixel means"
    if period == "Continuous":
        axes = ["frame", "k", "r"] if scope == "Segments" else ["frame"]
        reduction = f"{mean}, then root or ratio at each native frame"
    else:
        axes = ["t", "b", "k", "r"] if scope == "Segments" else ["b", "t"]
        reduction = (
            f"{mean}, linear phase interpolation of powers, then root or ratio"
            if signal == "Raw" else
            f"{mean}, native root or ratio, continuous filtering, then linear phase interpolation"
        )
    attrs = {
        "vessel": vessel, "velocity_conversion_applied": False,
        "quantity": "spectral_width" if sigma else "mean_psd_ratio",
        "dimDesc": axes, "unit": CHANNEL_UNITS[name],
        "region": {"bkg": "interpolated lumen", "W": "bilateral inner strips"}.get(
            name.partition("_")[2], "lumen"),
        "spatial_support": "unique sampled pixels" if scope == "Global" else "individual segment",
        "reduction": reduction,
        "definition": ("sqrt(mean M2 / full-field mean M0) / 1000" if sigma
                       else "mean high-band PSD / mean low-band PSD"),
        "source_paths": [video.name for video in (powers.videos[:2] if sigma else powers.videos[2:])],
        "signal_source": signal.lower(), "dt_seconds": powers.frame_interval_s,
    }
    # Keep raw segment datasets self-contained when copied into reviewed pair files.
    if (scope, period, signal) != ("Segments", "PerBeat", "Raw"):
        attrs["sampling_group"] = f"/{reference}"
    if period == "PerBeat":
        attrs.update(
            phase_endpoint="excluded",
            beat_interpolation="linear_powers" if signal == "Raw" else "linear_filtered_channel",
        )
    return attrs


def _pack_waveforms(
    signals: VesselChannels, powers: ArterialPowers, boundaries: np.ndarray,
    missed: np.ndarray, vessel: str, harmonics: int,
) -> dict[str, tuple]:
    """Process one channel and spatial scope at a time using the shared beat clock."""
    from pipelines.velocity_analysis.outputs.continuous import continuous_filter_attrs

    outputs = {}
    filter_attrs = continuous_filter_attrs(powers.frame_interval_s)
    for scope, continuous, beats in (
        ("Segments", signals.continuous, signals.per_beat),
        ("Global", signals.global_continuous, signals.global_per_beat),
    ):
        for name in CHANNEL_UNITS:
            raw, filtered = channel_waveforms(
                continuous[name], beats[name], boundaries=boundaries, missed=missed,
                dt_seconds=powers.frame_interval_s, cutoff_hz=DEFAULT_VELOCITY_SIGNAL_LOWPASS_HZ,
                harmonics=harmonics,
            )
            method = CHANNEL_METHODS[name]
            for period, signal, limited in CHANNEL_VARIANTS:
                root = EyeFlowOutputPaths.vessel_channels_root(
                    method, vessel, scope=scope, period=period, signal=signal, band_limited=limited,
                )
                series = raw if signal == "Raw" else filtered
                attrs = _signal_attrs(name, vessel, powers, scope=scope, period=period, signal=signal)
                if signal == "Filtered":
                    attrs.update(filter_attrs)
                    parent = EyeFlowOutputPaths.vessel_channels_root(
                        method, vessel, scope=scope, period="Continuous",
                        signal="Raw" if period == "Continuous" else "Filtered",
                    )
                    attrs["source_path"] = f"/{parent}/{name}"
                if limited:
                    parent = EyeFlowOutputPaths.vessel_channels_root(method, vessel, scope=scope, signal=signal)
                    attrs.update(
                        source_path=f"/{parent}/{name}",
                        band_limit_harmonics=harmonics,
                        band_limit_method="fourier_harmonic_truncation",
                        band_limit_highest_retained_harmonic=min(harmonics, signals.t.size // 2),
                        band_limit_includes_DC=True,
                        band_limit_reconstruction="matlab_magnitude",
                        band_limit_boundary="periodic_within_each_beat",
                    )
                    values = series.band_limited
                elif period == "PerBeat":
                    values = series.per_beat
                else:
                    values = series.continuous
                if scope == "Global" and period == "PerBeat":
                    values = values.T
                outputs[f"{root}/{name}"] = values, attrs
    return outputs


def pack_vessel_channels(
    signals: VesselChannels, masks: VesselMasks, powers: ArterialPowers,
    boundaries: np.ndarray, missed: np.ndarray, branch_labels: np.ndarray, *, vessel: str,
    harmonics: int,
) -> dict[str, tuple]:
    """Split the six measurements by method, with identical timing and support in each."""
    schema = EyeFlowOutputPaths.active()
    reference = {"artery": DV_ARTERY_MASK_PATH, "vein": DV_VEIN_MASK_PATH}[vessel]
    mask_path = getattr(schema.segmentation, vessel).mask
    outputs = _support(masks, powers.moment0.shape[1:])
    outputs[WALL_MASK] = serialize_spatial_image(masks.sampled_wall_mask), {
        "dimDesc": ["x", "y"], "coordinate_system": "image_pixel", "image_origin": "lower_left",
        "y_axis_direction": "increasing_toward_north", "unit": "1",
        "source": f"/{mask_path}",
        "radius_pixels": masks.radius_px, "footprint": "disk",
        "definition": "union of sampled inner strips of all segments with bilateral support",
    }
    channels = _pack_waveforms(signals, powers, boundaries, missed, vessel, harmonics)
    outputs.update({
        "t": (signals.t, {"unit": "1", "dimDesc": ["t"], "grid": "j/97, j=0..96"}),
        "beat_duration_s": (signals.beat_duration_s, {"unit": "s", "dimDesc": ["b"]}),
        "frame_interval_s": (powers.frame_interval_s, {"unit": "s"}),
        "spectral_rate_hz": (powers.spectral_rate_hz, {"unit": "Hz"}),
        "suspected_missed_beat": (missed, {"dimDesc": ["b"], "action": "channels missing"}),
        "wall_radius_px": (masks.radius_px, {
            "unit": "px", "definition": "inward disk erosion before branch and annulus clipping",
            "reference_edge": reference,
            "subpixels_per_axis": SUBPIXELS_PER_AXIS,
            "rim": "include unlabeled vessel edge pixels adjoining a single branch",
            "tracking": "fixed in HD coordinates, requires prior registration, no local tracking",
        }),
        "background_dilation_px": (DEFAULT_BACKGROUND_MASK_RADIUS_PX, {
            "unit": "px", "mask": "arteries and veins",
            "method": "Telea interpolation of M2 and each band power separately", "inpaint_radius_px": 5,
        }),
        "branch_ids": (np.arange(masks.rv.shape[0]), {"dimDesc": ["k"], "index_base": 0}),
        "radius_ids": (np.arange(masks.rv.shape[1]), {"dimDesc": ["r"], "index_base": 0}),
        "native_branch_labels": (branch_labels, {"dimDesc": ["k"]}),
    })
    for name, frames in (("beat_start_frame", boundaries[:-1]), ("beat_stop_frame", boundaries[1:])):
        outputs[name] = frames, {
            "dimDesc": ["b"], "index_base": 0, "source": "primary HD moments, arterial velocity",
            "timing": "maximum upstroke slope as pulse onset proxy",
            "detector_lowpass_hz": DEFAULT_VELOCITY_SIGNAL_LOWPASS_HZ,
        }
    outputs["fft_size"] = powers.fft_size, {"unit": "samples"}
    for name, bounds in BAND_LIMITS_HZ.items():
        outputs[name] = np.asarray(bounds), {"unit": "Hz", "domain": "absolute frequency"}
    for method in ("doppler_moments", "frequency_bands"):
        root = schema.vessel_channels_root(method, vessel)
        channels.update({f"{root}/{key}": value for key, value in outputs.items()})
    return channels
