"""Shared PNG/EPS export for EyeFlow figures."""

from __future__ import annotations

from pathlib import Path

from plotting.article import ARTICLE_DPI
from plotting.headless import close_figure

from .eps import EpsArtifactWriter, prepare_eps
from .png import PngArtifactWriter
from .deferred import defer_write


def save_article_figure_pair(
    output, fig, name: str | Path, *, stem: str | None = None, dpi: int = ARTICLE_DPI,
    bbox_inches=None,
) -> list[Path]:
    """Save one prepared article figure as PNG and EPS, then close it.

    ``name`` is the shared basename (subfolders and existing PNG/EPS extensions
    are accepted). Existing artifact writers own acquisition prefixes and paths.
    Draw once at export DPI using Agg and freeze layout for both formats. The
    default preserves the full canvas. Diagnostics can supply a crop shared
    by both formats.
    """
    managed = fig.canvas.manager is not None
    try:
        basename = Path(str(name).replace("\\", "/"))
        if basename.suffix.lower() in {".png", ".eps"}:
            basename = basename.with_suffix("")
        paths = [
            PngArtifactWriter(output, stem).path(f"{basename}.png"),
            EpsArtifactWriter(output, stem).path(f"{basename}.eps"),
        ]
        missing = [path for path in paths if not path.exists()]
        if missing and not defer_write(
            "article_pair", fig, missing, dpi=dpi, bbox_inches=bbox_inches,
        ):
            render_article_figure_pair(fig, missing, dpi=dpi, bbox_inches=bbox_inches)
        return paths
    finally:
        if managed:
            from matplotlib import pyplot as plt

            plt.close(fig)
        close_figure(fig)


def render_article_figure_pair(fig, paths, *, dpi, bbox_inches=None) -> None:
    """Apply the identical frozen layout policy in immediate and background saves."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    FigureCanvasAgg(fig)
    fig.set_dpi(dpi)
    fig.canvas.draw()
    fig.set_layout_engine("none")
    if bbox_inches == "tight":
        from matplotlib import rcParams

        bbox_inches = fig.get_tightbbox(fig.canvas.get_renderer()).padded(rcParams["savefig.pad_inches"])
    canvas_bounds = fig.bbox_inches.frozen() if bbox_inches is None else bbox_inches
    # The figure is owned by this writer. Render PNG before EPS-only changes.
    for path in sorted(paths, key=lambda p: Path(p).suffix.lower() == ".eps"):
        format_name = Path(path).suffix.lower().lstrip(".")
        if format_name not in {"png", "eps"}:
            raise ValueError(f"Unsupported article figure format: {path}")
        if format_name == "eps":
            prepare_eps(fig)
        fig.savefig(
            path, format=format_name, dpi=dpi, bbox_inches=canvas_bounds,
            pad_inches=0, transparent=False,
            facecolor=fig.get_facecolor(), edgecolor=fig.get_edgecolor(),
        )
