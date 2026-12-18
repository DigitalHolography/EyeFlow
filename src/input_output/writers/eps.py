"""Write Encapsulated PostScript figure artifacts for EyeFlow runs."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from plotting.article import prepare_article_fill_layer

from .artifact_names import acquisition_stem, prefixed_artifact_path, writer_artifact_path
from .deferred import save_figure_file
from .png import _close_figure


if TYPE_CHECKING:
    from matplotlib.collections import Collection
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch


class FigureArtifactWriter:
    """Write stem-prefixed EPS figures for one output namespace."""

    def __init__(self, output, stem: str | None = None) -> None:
        self.output = output
        self.stem = str(stem) if stem else acquisition_stem(output)

    def path(self, suffix: str) -> Path:
        return writer_artifact_path(self.output, _eps_output_type(), suffix, label=self.stem)

    def save_figure(self, fig, suffix: str, *, dpi: int = 150) -> Path:
        return write_eps_file(self.path(suffix), fig, dpi=dpi, close=True)


def write_eps_file(
    path: str | Path, fig, *, dpi: int = 150, stem: str | None = None,
    close: bool = False,
) -> Path:
    """Save a Matplotlib figure as EPS, creating parent directories."""

    target = prefixed_artifact_path(path, stem) if stem is not None else Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    try:
        if not close:
            from copy import deepcopy

            fig = deepcopy(fig)
        prepare_eps(fig)
        save_figure_file(target, fig, format="eps", dpi=dpi)
    finally:
        if close:
            _close_figure(fig)
    return target


def _blend(color, background: tuple[float, ...], alpha: float | None = None) -> tuple[float, ...]:
    """Composite one color over a solid surface, retaining invisible strokes."""
    from matplotlib.colors import to_rgba

    r, g, b, opacity = to_rgba(color, alpha)
    if opacity == 0:
        return (0., 0., 0., 0.)
    return tuple(opacity * c + (1 - opacity) * bg for c, bg in zip((r, g, b), background))


def prepare_eps(fig: Figure) -> None:
    """Composite overlapping data layers and keep foreground labels and strokes vector."""
    from matplotlib.legend import Legend

    paper = _blend(fig.get_facecolor(), (1., 1., 1.))
    for ax in fig.axes:
        background = _blend(ax.get_facecolor(), paper) if ax.axison else paper
        # A single Agg layer preserves overlaps, including the underlying image.
        if len(ax.images) > 1 or any(
            _has_translucent_fill(item) for item in (*ax.collections, *ax.patches)
        ):
            prepare_article_fill_layer(ax)
            # Include default zorder 1 fills even on versions using a strict cutoff.
            ax.set_rasterization_zorder(np.nextafter(1., 2.))
        for text in ax.texts:
            box = text.get_bbox_patch()
            if box is not None:
                _flatten_patch(box, background)
        for line in [*ax.get_xgridlines(), *ax.get_ygridlines(), *ax.lines]:
            _flatten_line(line, background)

    for legend in fig.findobj(Legend):
        ax = legend.axes
        background = _blend(ax.get_facecolor(), paper) if ax is not None else paper
        frame = legend.get_frame()
        _flatten_patch(frame, background)
        if legend.get_frame_on() and frame.get_facecolor()[3]:
            background = frame.get_facecolor()
        for patch in legend.get_patches():
            _flatten_patch(patch, background)
        for line in legend.get_lines():
            _flatten_line(line, background)


def _has_translucent_fill(item: Collection | Patch) -> bool:
    for colors in (item.get_facecolor(), item.get_edgecolor()):
        if len(colors):
            alpha = np.asarray(colors)[..., 3]
            if np.any((alpha > 0) & (alpha < 1)):
                return True
    return False


def _flatten_patch(patch: Patch, background: tuple[float, ...]) -> None:
    face, edge = patch.get_facecolor(), patch.get_edgecolor()
    patch.set_alpha(None)
    patch.set_facecolor(_blend(face, background))
    patch.set_edgecolor(_blend(edge, background))


def _flatten_line(line: Line2D, background: tuple[float, ...]) -> None:
    from matplotlib.colors import to_rgba

    alpha = line.get_alpha()
    if not 0 < to_rgba(line.get_color(), alpha)[3] < 1:
        return
    face = _blend(line.get_markerfacecolor(), background, alpha)
    edge = _blend(line.get_markeredgecolor(), background, alpha)
    line.set_color(_blend(line.get_color(), background, alpha))
    line.set_markerfacecolor(face)
    line.set_markeredgecolor(edge)
    line.set_alpha(None)


# Format-specific name for callers that do not use the shared writer name.
EpsArtifactWriter = FigureArtifactWriter


def _eps_output_type():
    from input_output.output_manager import OutputType

    return OutputType.EPS


__all__ = ["EpsArtifactWriter", "write_eps_file"]
