"""Render synchronized velocity maps and vessel distributions from acquisition frames."""

from __future__ import annotations

from contextlib import ExitStack
from math import ceil, isfinite
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from PIL import Image

from input_output.output_manager import OutputType
from input_output.writers.gif import open_gif_frames
from pipelines.velocity.semantics import resolve_velocity_semantics
from plotting.units import display_unit

from .flow_maps import _flow_map_renderer
from .signal_inputs import (
    HistogramData, display_velocity, histogram_matrix, velocity_range, vessel_histogram_masks,
)

if TYPE_CHECKING:
    from pipelines.topology_core.outputs import VesselNeighborhoods

    from ...models import VelocityAnalysis


_FRAME_INTERVAL_SECONDS = 0.05
_MAP_MAX_SIDE = 480
_PANEL_GAP = 12
_SUFFIXES = (
    "v_map.gif",
    "histogramVelocityartery.gif",
    "histogramVelocityvein.gif",
    "AVGflowVideoCombined.gif",
)


def export_velocity_flow_gifs(
    output, analysis: VelocityAnalysis, *, moment0ff_average: np.ndarray | None,
    vessel_neighborhoods: VesselNeighborhoods | None = None,
) -> list[Path]:
    """Export four looping GIFs with the same sampled frames and playback delays."""
    maps = analysis.velocity.maps
    video = maps.velocity
    if video is None or video.shape[0] == 0:
        raise ValueError("The frame-by-frame velocity map is unavailable.")
    source = analysis.source_data.source
    dt = source.holodoppler.timing.dt_seconds
    if not isfinite(dt) or dt <= 0:
        raise ValueError("Velocity GIFs require a positive finite frame interval.")

    frame_count = video.shape[0]
    stride = min(max(1, ceil(_FRAME_INTERVAL_SECONDS / dt)), max(1, frame_count // 2))
    frames = video[::stride]
    vessels = source.segmentation.vessels
    semantics = resolve_velocity_semantics(analysis.velocity)
    artery_section = vessels.artery & maps.section_mask
    vein_section = vessels.vein & maps.section_mask
    exclude = vessel_neighborhoods if semantics.method == "frequency_bands" else None
    artery_mask, vein_mask = vessel_histogram_masks(artery_section, vein_section, exclude=exclude)
    artery = histogram_matrix(frames, artery_mask)
    vein = histogram_matrix(frames, vein_mask)
    map_scale = max(artery.velocity_abs_max, vein.velocity_abs_max) or 1.0
    if exclude is not None:
        # Keep the map's color scale tied to the full vessel sections.
        vmin, vmax = velocity_range(frames, artery_section | vein_section) or (0.0, 0.0)
        map_scale = max(abs(vmin), abs(vmax)) or 1.0
    render_map = _flow_map_renderer(
        vessels.artery, vessels.vein,
        maps.background_average if moment0ff_average is None else moment0ff_average,
    )
    unit = display_unit(semantics.unit)
    render_artery = _histogram_renderer(artery, "Artery", "tab:red", unit)
    render_vein = _histogram_renderer(vein, "Vein", "tab:blue", unit)
    paths = [output.path_for(OutputType.GIF, suffix) for suffix in _SUFFIXES]

    with ExitStack() as cleanup:
        with ExitStack() as streams:
            writers = []
            for path in paths:
                writers.append(streams.enter_context(open_gif_frames(path)))
                cleanup.callback(path.unlink, missing_ok=True)
            for index, frame in enumerate(frames):
                start = index * stride * dt
                stop = min((index + 1) * stride, frame_count) * dt
                duration = max(20, 10 * (round(stop * 100) - round(start * 100)))
                normalized = np.minimum(np.abs(display_velocity(frame)), map_scale) / map_scale
                flow = Image.fromarray(np.rint(render_map(normalized) * 255).astype(np.uint8))
                flow.thumbnail((_MAP_MAX_SIDE, _MAP_MAX_SIDE))
                arterial = render_artery(index, start)
                venous = render_vein(index, start)
                combined = _combine_frames(flow, arterial, venous)
                for append, image in zip(writers, (flow, arterial, venous, combined), strict=True):
                    append(image, duration)
        cleanup.pop_all()
    return paths


def _histogram_renderer(histogram: HistogramData, title: str, color: str, unit: str):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(4.8, 2.4), dpi=100)
    canvas = FigureCanvasAgg(figure)
    figure.subplots_adjust(left=0.16, right=0.93, bottom=0.23, top=0.82)
    ax = figure.add_subplot()
    edges = np.linspace(histogram.vmin, histogram.vmax, histogram.counts.shape[0] + 1)
    trace = ax.stairs(histogram.counts[:, 0], edges, color=color, fill=True, animated=True)
    ax.set_xlim(histogram.vmin, histogram.vmax)
    ax.set_ylim(0, histogram.count_max * 1.05)
    ax.set_xlabel(f"Velocity ({unit})")
    ax.set_ylabel("Pixel count")
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
    ax.set_title(title, loc="left")
    time_label = ax.set_title("", loc="right")
    time_label.set_animated(True)
    canvas.draw()
    background = canvas.copy_from_bbox(figure.bbox)

    def render(index: int, elapsed_seconds: float) -> Image.Image:
        canvas.restore_region(background)
        trace.set_data(values=histogram.counts[:, index])
        time_label.set_text(f"{elapsed_seconds:.3f} s")
        ax.draw_artist(trace)
        ax.draw_artist(time_label)
        return Image.fromarray(np.asarray(canvas.buffer_rgba())).convert("RGB")

    return render


def _combine_frames(flow: Image.Image, artery: Image.Image, vein: Image.Image) -> Image.Image:
    height = artery.height + _PANEL_GAP + vein.height
    scale = _MAP_MAX_SIDE / max(flow.size)
    map_size = tuple(max(1, round(length * scale)) for length in flow.size)
    map_panel = flow.resize(map_size, resample=getattr(Image, "Resampling", Image).NEAREST)
    histogram_left = _MAP_MAX_SIDE + _PANEL_GAP
    combined = Image.new("RGB", (histogram_left + artery.width, height), "white")
    map_offset = ((_MAP_MAX_SIDE - map_panel.width) // 2, (height - map_panel.height) // 2)
    combined.paste(map_panel, map_offset)
    combined.paste(artery, (histogram_left, 0))
    combined.paste(vein, (histogram_left, artery.height + _PANEL_GAP))
    return combined
