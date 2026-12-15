"""Pipeline access to canonical HD/DV retinal source data."""

from __future__ import annotations

from dataclasses import replace
from typing import TYPE_CHECKING

import numpy as np

from app_settings import validate_velocity_estimation_method
from input_output.readers.canonical import (
    align_mask, align_spectrogram_frame, apply_mask_alignment,
    apply_optional_mask_alignment, apply_spatial_alignment,
    load_retinal_source_data as _read_retinal_source_data,
)
from retinal_source_data import RetinalSourceData

if TYPE_CHECKING:
    from input_output.schema import DopplerViewSource, HolodopplerSource
    from pipeline_engine import PipelineContext


def load_retinal_source_data(
    hd: HolodopplerSource,
    dv: DopplerViewSource,
    *,
    velocity_estimation_method: str = "doppler_moments",
    include_spectrograms: bool = True,
) -> RetinalSourceData:
    """Apply the analysis policy for an unavailable optic-disc measurement."""
    source = _read_retinal_source_data(
        hd,
        dv,
        velocity_estimation_method=velocity_estimation_method,
        include_spectrograms=include_spectrograms,
    )
    segmentation = source.segmentation
    if not segmentation.optic_disc.is_fallback:
        return source
    # Keep the native vein support for velocity background inpainting, but
    # disable venous measurement when DV supplied no usable optic disc.
    vessels = replace(
        segmentation.vessels,
        vein=np.zeros_like(segmentation.vessels.vein, dtype=bool),
        velocity_background_vein=segmentation.vessels.vein,
    )
    return replace(source, segmentation=replace(segmentation, vessels=vessels))


def load_vessel_topology_inputs(ctx: PipelineContext) -> RetinalSourceData:
    """Resolve the method-specific source while preserving shared topology fallback."""
    ctx.require_inputs("hd", "dv")
    cached = ctx.state.get("velocity_source")
    if isinstance(cached, RetinalSourceData) and (
        getattr(ctx, "velocity_estimation_method", None) in {None, cached.velocity_estimation_method}
    ):
        return cached
    hd = ctx.inputs.hd.as_holodoppler()
    dv = ctx.inputs.dv.as_dopplerview()
    method = getattr(ctx, "velocity_estimation_method", None)
    if method is None:
        failures = {}
        for candidate in ("doppler_moments", "frequency_bands"):
            try:
                return load_retinal_source_data(
                    hd, dv, velocity_estimation_method=candidate,
                    include_spectrograms=False,
                )
            except (KeyError, ValueError, TypeError) as exc:
                failures[candidate] = str(exc)
        raise ValueError(f"No usable retinal source for shared topology: {failures}")
    return load_retinal_source_data(
        hd, dv, velocity_estimation_method=validate_velocity_estimation_method(method),
        include_spectrograms=False,
    )


__all__ = [
    "align_mask", "align_spectrogram_frame", "apply_mask_alignment",
    "apply_optional_mask_alignment", "apply_spatial_alignment",
    "load_retinal_source_data", "load_vessel_topology_inputs",
]
