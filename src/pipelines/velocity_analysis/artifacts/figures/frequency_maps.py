"""Frequency and delta-frequency map figure exporters."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from input_output.schema.eyeflow_output import VELOCITY_WORKFLOW_FOLDERS
from input_output.writers.png import FigureArtifactWriter as FigureWriter

from .common import (
    PulseFigureContext,
    display_frequency as _display_frequency,
    display_velocity as _display_velocity,
)
from .plotting import (
    _heatmap_with_colorbar,
    _image_map,
    _matlab_vessel_colormap,
    _mask_background_map,
    _velocity_gradient_values,
)


def _export_frequency_maps(
    writer: FigureWriter,
    ctx: PulseFigureContext,
) -> list[Path]:
    paths: list[Path] = []
    maps = ctx.velocity.maps
    f_bkg_avg = _display_frequency(maps.frms_background_average)
    f_avg = _display_frequency(maps.frms_average)
    df_mean = _display_frequency(maps.delta_frms_average)
    paths.extend(
        _heatmap_with_colorbar(
            writer,
            f_bkg_avg,
            "f_bkg_map.png",
            "f_bkg_colorBar.png",
            cmap="gray",
            label="background RMS frequency (kHz)",
        )
    )
    reconstruction_mask = maps.background_reconstruction_mask
    if reconstruction_mask is not None and np.any(reconstruction_mask & np.isfinite(f_bkg_avg)):
        paths.append(
            _image_map(
                writer,
                f_bkg_avg,
                "f_bkg_reconstructed_map.png",
                cmap="gray",
                colorbar=True,
                label="Reconstructed background (kHz)",
                mask=reconstruction_mask,
            )
        )
    paths.extend(
        _heatmap_with_colorbar(
            writer,
            np.where(ctx.vessel_section_mask, df_mean, np.nan),
            "df_map_vessel.png",
            "df_colorBar_vessel.png",
            cmap="gray",
            label="Delta Doppler RMS frequency (kHz)",
        )
    )
    paths.extend(
        _heatmap_with_colorbar(
            writer,
            df_mean,
            "df_map.png",
            "df_colorBar.png",
            cmap="gray",
            label="Delta Doppler RMS frequency (kHz)",
        )
    )
    paths.append(
        _image_map(
            writer,
            np.where(ctx.vessel_section_mask, df_mean, 0.0),
            "map_df_vessel.png",
            cmap="turbo",
            colorbar=True,
            label="kHz",
        )
    )
    velocity_values = _velocity_gradient_values(
        _display_velocity(maps.velocity_average_masked),
        ctx.section_mask,
        None,
    )
    paths.extend(
        _heatmap_with_colorbar(
            writer,
            f_avg,
            "f_map.png",
            "f_map_colorbar.png",
            cmap="gray",
            label="RMS frequency (kHz)",
            colorbar_pair=True,
        )
    )
    background = f_avg if ctx.moment0ff_average is None else ctx.moment0ff_average
    for vessel, mask, color in (
        ("artery", ctx.artery_mask, "red"),
        ("vein", ctx.vein_mask, "blue"),
    ):
        cmap = _matlab_vessel_colormap(vessel)
        artifact_paths = _mask_background_map(
            writer, background, mask, f"{vessel}_seg_map_bkg.png",
            color=color, cmap=cmap, values=velocity_values, borderless=vessel == "artery",
        )
        paths.extend(artifact_paths)
        writer.register_artifact(
            "vessel_map", vessel,
            next(path for path in artifact_paths if path.suffix.lower() == ".png"),
        )
        if vessel == "artery" and ctx.vessel_neighborhoods is not None:
            masks = ctx.vessel_neighborhoods
            side, neighborhood = (
                ("inner", masks.artery_inner) if ctx.velocity_semantics.method == "frequency_bands"
                else ("outer", masks.artery_outer)
            )
            manager = writer.output.manager.for_artifact_namespace(
                VELOCITY_WORKFLOW_FOLDERS["frequency_bands"],
            )
            paths.extend(_mask_background_map(
                FigureWriter(manager, writer.stem), background, mask,
                f"artery_seg_map_bkg_{side}_neighborhood.png",
                color=color, cmap=cmap, values=velocity_values, borderless=True,
                neighborhood=neighborhood,
            ))
    return paths
