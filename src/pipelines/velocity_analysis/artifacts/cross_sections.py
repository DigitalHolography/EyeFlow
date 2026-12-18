"""Export per-segment cross-section images."""

from __future__ import annotations

import pickle
from pathlib import Path

import numpy as np

from input_output.output_manager import OutputManager
from input_output.writers.png import save_raster_pair
from pipeline_engine.context import PipelineOutput

from ..models import VelocitySegmentResult


def export_rotated_mean_pngs(
    output: PipelineOutput,
    result: VelocitySegmentResult,
    vessel_folder: str,
) -> list[Path]:
    """Export every valid unmasked and masked rotated time-mean image."""
    return _export_mean_images(output, vessel_folder, *_mean_images(result))


def snapshot_rotated_mean_pngs(
    path: Path, segments: dict[str, VelocitySegmentResult],
) -> None:
    """Pack the valid images together so the renderer owns the per-file work."""
    with path.open("wb") as stream:
        pickle.dump({name: _mean_images(result) for name, result in segments.items()}, stream, protocol=5)


def export_rotated_mean_snapshot(path: Path, manager: OutputManager) -> list[Path]:
    with path.open("rb") as stream:
        snapshots = pickle.load(stream)
    paths = []
    for vessel_folder, images in snapshots.items():
        paths.extend(_export_mean_images(manager, vessel_folder, *images))
    return paths


def _mean_images(result: VelocitySegmentResult) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    profile = result.profile
    valid_segments = np.asarray(profile.topology.valid_segments, dtype=bool)
    rings, columns = np.nonzero(valid_segments)
    branches = np.asarray(profile.topology.native.branch_ids, dtype=np.int32)[columns]
    return (rings, branches, np.asarray(profile.mean_images.unmasked[valid_segments], dtype=np.float32),
            np.asarray(profile.mean_images.masked[valid_segments], dtype=np.float32))


def _export_mean_images(
    output: OutputManager | PipelineOutput, vessel_folder: str, rings: np.ndarray, branches: np.ndarray,
    unmasked: np.ndarray, masked: np.ndarray,
) -> list[Path]:
    paths: list[Path] = []
    for root_folder, images in (("rotated_mean", unmasked), ("rotated_mean_masked", masked)):
        for ring_index, branch_id, image in zip(rings, branches, images, strict=True):
            filename = f"{root_folder}/{vessel_folder}/ring_{ring_index + 1:03d}_branch_{branch_id:03d}.png"
            paths.extend(save_raster_pair(output, image, filename))
    return paths
