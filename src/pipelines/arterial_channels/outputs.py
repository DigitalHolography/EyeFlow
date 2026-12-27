"""HDF5 contract for uncorrected segment channels and sampling support."""

from __future__ import annotations

import numpy as np

from calculations.arterial_channels import ArterialChannels
from calculations.topology.arterial_masks import ArterialMasks, SUBPIXELS_PER_AXIS
from calculations.topology.morphology import DEFAULT_BACKGROUND_MASK_RADIUS_PX
from input_output.schema import EyeFlowOutputPaths
from input_output.schema.arterial_inputs import (
    ArterialPowers, BAND_LIMITS_HZ, CHANNEL_UNITS, WALL_QC_RGB,
)
from input_output.schema.doppler_view import DV_ARTERY_MASK_PATH
from input_output.schema.output_payload import DatasetValue
from input_output.schema.serialization import serialize_spatial_image
from pipelines.velocity.signal_processing import DEFAULT_VELOCITY_SIGNAL_LOWPASS_HZ


def _wall_qc_image(
    masks: ArterialMasks, artery_mask: np.ndarray,
) -> DatasetValue:
    """Render the bilateral I support on the full aligned DopplerView mask.

    A pixel can occur in overlapping annuli. Keep both side bits where the
    local sampling direction assigns it to opposite sides in two segments.
    """
    if artery_mask.dtype.kind != "b" or artery_mask.shape != masks.wall_coverage.shape:
        raise ValueError("The original artery mask must match the native wall coverage grid.")
    sides = np.zeros(artery_mask.shape, dtype=np.uint8)
    for index in np.ndindex(masks.wall.shape):
        if masks.wall[index].size:
            sides.flat[masks.wall_left[index]] |= 1
            sides.flat[masks.wall_right[index]] |= 2
    if np.any(sides[~artery_mask]):
        raise ValueError("Inner strip pixels must lie inside the original artery mask.")

    # Keep every positive-area pixel visible, including fractional edge pixels.
    palette = np.array([
        [0, 0, 0], [110, 110, 110], [0, 214, 245], [255, 181, 35], [255, 84, 168],
    ], dtype=np.uint8)
    image = palette[artery_mask.astype(np.uint8) + sides]
    # The display image uses native raster order, independently of the 2-D maps.
    attrs = {
        "dimDesc": ["y", "x", "rgb"], "origin": "upper_left",
        "source_mask": DV_ARTERY_MASK_PATH, "wall_radius_px": masks.radius_px,
        "support": "all bilateral I segments in the recording, positive coverage",
        "sides": "left and right in each local sampling frame",
        "legend": ["background", "artery", "left", "right", "both sides across segments"],
        "legend_rgb": palette,
    }
    return DatasetValue(image, attrs, h5_options={"truecolor_image": True, "compression": "gzip"})


def _support(masks: ArterialMasks, shape: tuple[int, int]) -> dict[str, tuple | DatasetValue]:
    """Record both sides, including pixels in one-sided segments unusable for I."""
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
        "definition": "fraction of each native arterial pixel in the strip before side selection",
    }
    for axis, center in (("x", center_x), ("y", center_y)):
        outputs[f"segment_center_{axis}_px"] = center, {
            "dimDesc": ["k", "r"], "unit": "px", "origin": "lower_left", "index_base": 0,
        }
    valid = (outputs["wall_left_pixel_count"][0] > 0) & (outputs["wall_right_pixel_count"][0] > 0)
    outputs["valid_segments"] = valid, {
        "dimDesc": ["k", "r"], "definition": "bilateral inner support, independent of signal quality",
    }
    return outputs


def pack_arterial_channels(
    signals: ArterialChannels, masks: ArterialMasks, powers: ArterialPowers,
    boundaries: np.ndarray, missed: np.ndarray, branch_labels: np.ndarray,
    *, artery_mask: np.ndarray,
) -> dict[str, tuple | DatasetValue]:
    """Store the six arrays together, without reshaping through a velocity namespace."""
    root = EyeFlowOutputPaths.active().arterial_channels_root
    outputs = _support(masks, powers.moment0.shape[1:])
    outputs[WALL_QC_RGB] = _wall_qc_image(masks, artery_mask)
    for name, unit in CHANNEL_UNITS.items():
        mean = "coverage-weighted pixel means" if name.endswith("_I") else "equal pixel means"
        outputs[name] = signals.per_beat[name], {
            "dimDesc": ["t", "b", "k", "r"], "unit": unit,
            "region": {"bkg": "interpolated lumen", "I": "bilateral inner strips"}.get(
                name.partition("_")[2], "lumen"),
            "reduction": f"{mean}, linear phase interpolation of powers, then root or ratio",
            "definition": ("sqrt(mean M2 / full-field mean M0) / 1000" if name.startswith("sigma")
                           else "mean high-band PSD / mean low-band PSD"),
            "source_paths": [video.name for video in (
                powers.videos[:2] if name.startswith("sigma") else powers.videos[2:])],
        }
    outputs.update({
        "t": (signals.t, {"unit": "1", "dimDesc": ["t"], "grid": "j/97, j=0..96"}),
        "beat_duration_s": (signals.beat_duration_s, {"unit": "s", "dimDesc": ["b"]}),
        "frame_interval_s": (powers.frame_interval_s, {"unit": "s"}),
        "spectral_rate_hz": (powers.spectral_rate_hz, {"unit": "Hz"}),
        "suspected_missed_beat": (missed, {"dimDesc": ["b"], "action": "channels missing"}),
        "wall_radius_px": (masks.radius_px, {
            "unit": "px", "definition": "inward disk erosion before branch and annulus clipping",
            "reference_edge": DV_ARTERY_MASK_PATH,
            "subpixels_per_axis": SUBPIXELS_PER_AXIS,
            "rim": "include unlabeled arterial edge pixels adjoining a single branch",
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
    return {f"{root}/{key}": value for key, value in outputs.items()}
