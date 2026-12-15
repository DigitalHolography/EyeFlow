"""Resolve existing raster artifacts for report presentations."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from input_output.reports.pdf_report import load_first_image
from input_output.schema.eyeflow_output import VELOCITY_WORKFLOW_FOLDERS
from input_output.writers.artifact_names import prefixed_artifact_path, suffixed_artifact_path
from input_output.writers.png import ReportImagePaths

ANALYSIS_ARTIFACTS = {
    "histogram": lambda vessel: Path(f"histogramVelocity{vessel}.png"),
    "velocity_colorbar": lambda vessel: (
        Path(f"colorbar_v_{vessel.title()}.png")
    ),
    "branch_identity": lambda vessel: (
        Path("branch_identity")
        / f"{vessel}_13_substack_boxes_on_labels_with_rings.png"
    ),
    "lumen_diameter": lambda vessel: (
        Path("lumen_diameter") / f"{vessel}_lumen_diameter_distribution.png"
    ),
    "blood_volume_rate": lambda vessel: (
        Path("blood_volume_rate") / f"{vessel}_blood_volume_rate.png"
    ),
}
ANALYSIS_GRAPH_TITLES = {
    "histogram": "Velocity Distribution over Time",
    "branch_identity": "Branch Identity and Sampling Regions",
    "lumen_diameter": "Lumen-Diameter Distribution",
    "blood_volume_rate": "Mask-Derived Blood-Volume Rate",
}


def _moments_artifact_candidates(png_dir: Path, stem: str, name: str | Path) -> tuple[Path, Path]:
    original = png_dir / prefixed_artifact_path(name, stem)
    return suffixed_artifact_path(original, VELOCITY_WORKFLOW_FOLDERS["doppler_moments"]), original


def load_velocity_artifact(
    png_dir: Path | None,
    folder_name: str,
    kind: str,
    vessel: str,
    report_images: ReportImagePaths,
) -> np.ndarray | None:
    """Prefer a registered artifact, with the established filename fallback."""
    candidates = []
    registered = report_images.get((kind, vessel))
    if registered is not None:
        candidates.append(Path(registered))
    if png_dir is not None:
        suffixes = {"vessel_map": f"{vessel}_seg_map_bkg.png"}
        candidates.extend(_moments_artifact_candidates(Path(png_dir), folder_name, suffixes[kind]))
    return load_first_image(candidates)


def load_analysis_artifact(
    png_dir: Path | None,
    folder_name: str,
    kind: str,
    vessel: str,
) -> np.ndarray | None:
    """Load a report artifact from its canonical PNG subfolder."""
    if png_dir is None:
        return None
    suffix = ANALYSIS_ARTIFACTS[kind](vessel)
    return load_first_image(_moments_artifact_candidates(Path(png_dir), folder_name, suffix))


__all__ = [
    "ANALYSIS_GRAPH_TITLES",
    "load_analysis_artifact",
    "load_velocity_artifact",
]
