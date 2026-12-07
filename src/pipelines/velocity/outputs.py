"""HDF5 output packing for base retinal-velocity products."""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np

from input_output.schema import EyeFlowOutputPaths
from input_output.schema.eyeflow_output import (
    VELOCITY_WORKFLOW_ROOTS,
    band_ratio_simple_velocity_path,
)
from input_output.schema.output_payload import DatasetValue
from input_output.schema.provenance import processing_summary_keys
from input_output.schema.serialization import serialize_spatial_image
from retinal_source_data import VesselMasks

from .background_masks import dilate_background_mask, erode_background_mask
from .models import RetinalVelocity, RetinalVelocityData
from .semantics import velocity_dataset_attrs


def pack_velocity_outputs(
    velocity: RetinalVelocity,
    output_paths: EyeFlowOutputPaths | str | None = None,
) -> dict[str, object]:
    """Pack average maps and cardiac-cycle timing from the core result."""

    schema = _resolve_output_paths(output_paths)
    analysis_paths = schema.analysis
    cycle_paths = schema.cardiac_cycle
    spectral = velocity.cardiac_cycle.spectral
    velocity_attrs = velocity_dataset_attrs(velocity)
    # Diagnostics belong to the base maps, rather than processing-group attrs
    # (which intentionally retain only the small workflow summary).
    velocity_attrs.update({key: value for key, value in velocity.provenance.items()
                           if key.startswith("band_lf_") and
                           (key.endswith("_count") or key.endswith("_threshold"))})
    frequency_attrs = {
        key: value
        for key, value in velocity_attrs.items()
        if key not in {"unit", "velocity_quantity"}
    }
    frequency_attrs.update({"unit": "Hz", "quantity": "rms_frequency"})
    timing_attrs = {
        key: value for key, value in velocity.provenance.items()
        if key.startswith("cardiac_cycle_detection_")
    }
    outputs = {
        analysis_paths.velocity_map_avg_masked: _spatial_map_value(
            velocity.maps.velocity_average_masked,
            attrs=velocity_attrs,
        ),
        analysis_paths.fRMS_avg: _spatial_map_value(
            velocity.maps.frms_average,
            attrs=frequency_attrs,
        ),
        analysis_paths.fRMS_bkg_avg: _spatial_map_value(
            velocity.maps.frms_background_average,
            attrs=frequency_attrs,
        ),
        cycle_paths.systolic_peak_frame_indices: metric_value(
            velocity.cycle_boundary_indexes,
            attrs=timing_attrs,
        ),
        cycle_paths.systolic_cycle_duration_seconds: metric_value(
            velocity.cycle_durations_seconds,
            unit="s",
            attrs=timing_attrs,
        ),
        cycle_paths.spectral_fundamental_frequency_hz: metric_value(
            spectral.fundamental_hz,
            unit="Hz",
        ),
        cycle_paths.spectral_heart_rate_bpm: metric_value(
            spectral.heart_rate_bpm,
            unit="bpm",
        ),
        cycle_paths.spectral_heart_rate_standard_error_bpm: metric_value(
            spectral.heart_rate_ste_bpm,
            unit="bpm",
        ),
        cycle_paths.spectral_period_seconds: metric_value(
            spectral.period_seconds,
            unit="s",
        ),
    }
    simple = getattr(velocity.maps, "velocity_average_simple", None)
    if simple is not None:
        canonical = analysis_paths.velocity_map_avg_masked
        signed_attrs = {**velocity_attrs, "velocity_background_removal": "signed_rms_difference"}
        outputs[canonical] = _spatial_map_value(velocity.maps.velocity_average_masked, attrs=signed_attrs)
        outputs[band_ratio_simple_velocity_path(canonical)] = _spatial_map_value(
            simple, attrs={**velocity_attrs, "velocity_background_removal": "linear_subtraction"},
        )
    return outputs


def pack_vessel_background_outputs(
    estimate: RetinalVelocityData, vessels: VesselMasks,
) -> dict[str, DatasetValue]:
    """Export each vessel's footprint of the actual reconstructed frequency map."""
    segmentation = EyeFlowOutputPaths.active().segmentation
    provenance = estimate.provenance
    method = provenance["velocity_estimation_method"]
    is_inner = method == "frequency_bands"
    radius = int(provenance["velocity_background_mask_radius_px"])
    dilation_radius = int(provenance.get("velocity_background_mask_dilation_radius_px", radius))
    summary_keys = processing_summary_keys(VELOCITY_WORKFLOW_ROOTS[method])
    attrs = velocity_dataset_attrs(estimate)
    attrs.pop("velocity_quantity")
    attrs.update({
        key: provenance[key] for key in summary_keys - {"velocity_unit"} if key in provenance
    })
    attrs.update({"unit": "Hz", "quantity": "rms_frequency", "temporal_aggregation": "mean"})
    vein = vessels.velocity_background_vein
    if vein is None:
        vein = vessels.vein

    outputs = {}
    for paths, vessel_mask in ((segmentation.artery, vessels.artery), (segmentation.vein, vein)):
        footprint = dilate_background_mask(vessel_mask, dilation_radius)
        if is_inner:
            footprint = erode_background_mask(footprint, radius)
        footprint &= estimate.maps.background_reconstruction_mask
        data, spatial_attrs = _spatial_map_value(
            np.where(footprint, estimate.maps.frms_background_average, np.nan), attrs=attrs,
        )
        path = paths.inner_background if is_inner else paths.outer_background
        outputs[path] = DatasetValue(
            data, spatial_attrs, h5_options={"compression": "gzip", "sparse_nan_chunks": True},
        )
    return outputs


def _spatial_map_value(
    data,
    *,
    attrs: dict[str, object] | None = None,
):
    """Pack a map in the published BranchLabelMap spatial frame.

    Calculation arrays use ``(y, x)`` with an upper-left image origin. The
    segmentation maps publish ``(x, y)`` with a lower-left origin, so apply
    the same vertical flip followed by transpose at the output boundary.
    """

    image = np.asarray(data)
    if image.ndim != 2:
        raise ValueError(
            "ProcessingMoments/Maps values must be 2-D spatial images, "
            f"got shape {image.shape}."
        )
    output_attrs: dict[str, object] = dict(attrs or {})
    output_attrs.update(
        {
            "coordinate_system": "image_pixel",
            "image_origin": "lower_left",
            "y_axis_direction": "increasing_toward_north",
        }
    )
    published = serialize_spatial_image(image)
    return metric_value(
        published,
        dim_desc=("x", "y"),
        attrs=output_attrs,
    )


def metric_value(
    data,
    *,
    unit: str | None = None,
    dim_desc: Iterable[str] | None = None,
    attrs: dict[str, object] | None = None,
):
    output_attrs: dict[str, object] = dict(attrs or {})
    if unit:
        output_attrs["unit"] = unit
    if dim_desc:
        output_attrs["dimDesc"] = list(dim_desc)
    value = metric_data(data)
    return (value, output_attrs) if output_attrs else value


def metric_data(data):
    if isinstance(data, bool):
        return data
    if isinstance(data, float):
        return np.float32(data)
    if isinstance(data, int):
        return np.int32(data)
    if isinstance(data, complex):
        return np.complex64(data)
    value = np.asarray(data)
    if value.dtype.kind == "f":
        return value.astype(np.float32, copy=False)
    if value.dtype.kind == "c":
        return value.astype(np.complex64, copy=False)
    if value.dtype.kind == "i":
        return value.astype(np.int32, copy=False)
    if value.dtype.kind == "u":
        return value.astype(np.uint32, copy=False)
    return value


def _resolve_output_paths(
    output_paths: EyeFlowOutputPaths | str | None,
) -> EyeFlowOutputPaths:
    if isinstance(output_paths, EyeFlowOutputPaths):
        return output_paths
    return EyeFlowOutputPaths.active(output_paths)


__all__ = [
    "metric_data",
    "metric_value",
    "pack_vessel_background_outputs",
    "pack_velocity_outputs",
]
