"""Velocity-map, histogram, and combined visualization exporters."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .signal_inputs import (
    HistogramData,
    histogram_matrix as _histogram_matrix,
    vessel_histogram_masks,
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
    _horizontal_colorbar,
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
        *_colorbar(
            writer,
            "colorbar_v_Artery.png",
            cmap=_matlab_vessel_colormap("artery"),
            vmin=0.0,
            vmax=vmax,
            label=ctx.velocity_colorbar_label,
        ),
        *_colorbar(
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
    exclude = ctx.vessel_neighborhoods if ctx.velocity_semantics.method == "frequency_bands" else None
    artery_mask, vein_mask = vessel_histogram_masks(
        ctx.artery_section_mask, ctx.vein_section_mask, exclude=exclude,
    )
    histogram_video = velocity_avg_display[None, :, :] if velocity_map is None else velocity_map
    artery_histogram = _histogram_matrix(histogram_video, artery_mask)
    vein_histogram = _histogram_matrix(histogram_video, vein_mask)
    paths.extend(_histogram_plot(writer, ctx, artery_histogram, "histogramVelocityartery.png", "artery"))
    paths.extend(_histogram_plot(writer, ctx, vein_histogram, "histogramVelocityvein.png", "vein"))
    paths.append(_combined_plot(writer, ctx, flow_rgb, artery_histogram, vein_histogram))
    return paths

def _histogram_plot(
    writer: FigureWriter,
    ctx: PulseFigureContext,
    histo: HistogramData,
    suffix: str,
    vessel: str,
) -> list[Path]:
    fig, ax = _plt().subplots(figsize=(6.0, 2.75))
    extent = [0, histo.counts.shape[1] * ctx.dt_seconds, histo.vmin, histo.vmax]
    cmap = _vessel_histogram_colormap(vessel)
    ax.imshow(
        histo.counts,
        aspect="auto",
        origin="lower",
        extent=extent,
        cmap=cmap,
        interpolation="nearest",
        vmin=0,
        vmax=histo.count_max,
    )
    ax.set_facecolor("black")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel(ctx.velocity_axis_label)
    _style_axes(ax)
    paths = writer.save_figure_pair(fig, suffix)
    colorbar = _horizontal_colorbar(cmap=cmap, vmin=0.0, vmax=1.0, label="Normalized probability")
    return paths + writer.save_figure_pair(colorbar, f"{Path(suffix).stem}_colorbar.png")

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
    artery_histogram: HistogramData,
    vein_histogram: HistogramData,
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
    for ax, histo, title, vessel, xlabel in (
        (hist_axes[0], artery_histogram, "Artery", "artery", ""),
        (hist_axes[1], vein_histogram, "Vein", "vein", "Time (s)"),
    ):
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
