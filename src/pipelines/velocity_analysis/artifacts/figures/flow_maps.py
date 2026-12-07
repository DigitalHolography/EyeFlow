"""Velocity-map, histogram, and combined visualization exporters."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .signal_inputs import (
    histogram_matrix as _histogram_matrix,
)
from calculations.math.arrays import rescale as _rescale
from input_output.writers.png import FigureArtifactWriter as FigureWriter

from .common import (
    PulseFigureContext,
    _plt,
    display_velocity as _display_velocity,
)
from .plotting import (
    _colorbar,
    _image_map,
    _matlab_vessel_colormap,
    _style_axes,
    _velocity_gradient_values,
)


def _export_flow_maps(writer: FigureWriter, ctx: PulseFigureContext) -> list[Path]:
    velocity_map = ctx.velocity.maps.velocity
    velocity_avg = np.asarray(
        ctx.velocity.maps.velocity_average_masked,
        dtype=np.float32,
    )
    velocity_avg_display = _display_velocity(velocity_avg)
    vmax = _velocity_colorbar_vmax(velocity_avg_display, ctx.section_mask, None)
    paths = [
        _image_map(
            writer,
            np.where(ctx.artery_section_mask, velocity_avg_display, 0.0),
            "map_v_Artery.png",
            cmap=_matlab_vessel_colormap("artery"),
            colorbar=True,
            label=ctx.velocity_colorbar_label,
        ),
        _image_map(
            writer,
            np.where(ctx.vein_section_mask, velocity_avg_display, 0.0),
            "map_v_Vein.png",
            cmap=_matlab_vessel_colormap("vein"),
            colorbar=True,
            label=ctx.velocity_colorbar_label,
        ),
        _image_map(
            writer,
            np.where(ctx.vessel_section_mask, velocity_avg_display, 0.0),
            "map_v_Vessel.png",
            cmap="turbo",
            colorbar=True,
            label=ctx.velocity_colorbar_label,
        ),
        _colorbar(
            writer,
            "colorbar_v_Artery.png",
            cmap=_matlab_vessel_colormap("artery"),
            vmin=0.0,
            vmax=vmax,
            label=ctx.velocity_colorbar_label,
        ),
        _colorbar(
            writer,
            "colorbar_v_Vein.png",
            cmap=_matlab_vessel_colormap("vein"),
            vmin=0.0,
            vmax=vmax,
            label=ctx.velocity_colorbar_label,
        ),
    ]
    flow_rgb = _flow_rgb(ctx, velocity_avg_display, None)
    writer.save_image(flow_rgb, "v_map.png")
    paths.append(writer.path("v_map.png"))
    hist_artery = _histogram_plot(
        writer,
        ctx,
        velocity_map,
        ctx.artery_section_mask,
        "histogramVelocityartery.png",
        "artery",
    )
    hist_vein = _histogram_plot(
        writer,
        ctx,
        velocity_map,
        ctx.vein_section_mask,
        "histogramVelocityvein.png",
        "vein",
    )
    paths.extend(hist_artery)
    paths.extend(hist_vein)
    paths.append(_combined_plot(writer, ctx, flow_rgb, velocity_map))
    return paths

def _histogram_plot(
    writer: FigureWriter,
    ctx: PulseFigureContext,
    velocity_map: np.ndarray | None,
    mask: np.ndarray,
    suffix: str,
    vessel: str,
) -> list[Path]:
    if velocity_map is None:
        velocity_map = _display_velocity(
            np.asarray(
                ctx.velocity.maps.velocity_average_masked,
                dtype=np.float32,
            )
        )[None, :, :]
    histo = _histogram_matrix(velocity_map, mask)
    fig, ax = _plt().subplots(figsize=(6.0, 2.75))
    extent = [0, velocity_map.shape[0] * ctx.dt_seconds, histo.vmin, histo.vmax]
    ax.imshow(
        histo.counts,
        aspect="auto",
        origin="lower",
        extent=extent,
        cmap=_vessel_histogram_colormap(vessel),
        interpolation="nearest",
        vmin=0,
        vmax=histo.count_max,
    )
    ax.set_facecolor("black")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel(ctx.velocity_axis_label)
    _style_axes(ax)
    return writer.save_figure_pair(fig, suffix)

def _vessel_histogram_colormap(vessel: str):
    return _matlab_vessel_colormap(vessel)

def _velocity_colorbar_vmax(
    velocity_avg: np.ndarray,
    section_mask: np.ndarray,
    velocity_map: np.ndarray | None,
) -> float:
    del velocity_map
    section_values = np.asarray(velocity_avg, dtype=np.float32)[section_mask]
    finite = np.isfinite(section_values)
    if not np.any(finite):
        return 1.0
    vmax = float(np.nanmax(np.abs(section_values[finite])))
    return vmax if vmax > 0.0 else 1.0

def _combined_plot(
    writer: FigureWriter,
    ctx: PulseFigureContext,
    flow_rgb: np.ndarray,
    velocity_map: np.ndarray | None,
) -> Path:
    fig = _plt().figure(figsize=(8.8, 5.5), constrained_layout=True)
    grid = fig.add_gridspec(
        2,
        2,
        width_ratios=(1.25, 1.0),
        height_ratios=(1.0, 1.0),
        hspace=0.18,
    )
    map_ax = fig.add_subplot(grid[:, 0])
    hist_axes = (fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[1, 1]))
    map_ax.imshow(flow_rgb)
    map_ax.axis("off")
    for ax, mask, title, vessel, xlabel in (
        (hist_axes[0], ctx.artery_section_mask, "Artery", "artery", ""),
        (hist_axes[1], ctx.vein_section_mask, "Vein", "vein", "Time (s)"),
    ):
        histogram_source = (
            velocity_map
            if velocity_map is not None
            else _display_velocity(
                np.asarray(ctx.velocity.maps.velocity_average_masked)
            )[None, :, :]
        )
        histo = _histogram_matrix(
            histogram_source,
            mask,
        )
        extent = [0, histo.counts.shape[1] * ctx.dt_seconds, histo.vmin, histo.vmax]
        ax.imshow(
            histo.counts,
            aspect="auto",
            origin="lower",
            extent=extent,
            cmap=_vessel_histogram_colormap(vessel),
            interpolation="nearest",
            vmin=0,
            vmax=histo.count_max,
        )
        ax.set_facecolor("black")
        ax.set_title(title, pad=3)
        ax.set_xlabel(xlabel, labelpad=2)
        ax.set_ylabel(ctx.velocity_axis_label, labelpad=2)
        _style_axes(ax)
    return writer.save_figure(fig, "AVGflowVideoCombined.png", dpi=150)

def _flow_rgb(
    ctx: PulseFigureContext,
    velocity_avg: np.ndarray,
    velocity_map: np.ndarray | None = None,
) -> np.ndarray:
    background = ctx.moment0ff_average
    render = _flow_map_renderer(
        ctx.artery_mask, ctx.vein_mask, ctx.moment0_average if background is None else background,
    )
    return render(_velocity_gradient_values(velocity_avg, ctx.section_mask, velocity_map))


def _flow_map_renderer(artery_mask, vein_mask, background):
    gray = _rescale(background)
    background_rgb = np.repeat(gray[..., None], 3, axis=-1)
    overlap = artery_mask & vein_mask
    regions = (
        (artery_mask & ~overlap, _matlab_vessel_colormap("artery")),
        (vein_mask & ~overlap, _matlab_vessel_colormap("vein")),
        (overlap, _matlab_vessel_colormap("av")),
    )

    def render(normalized_velocity):
        rgb = background_rgb.copy()
        for mask, colormap in regions:
            rgb[mask] = colormap(normalized_velocity[mask])[..., :3]
        return np.clip(rgb, 0, 1)

    return render
