"""Tests for per-segment velocity-map mosaic AVI export."""

from __future__ import annotations

import json
import struct
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from input_output.output_manager import OutputType  # noqa: E402
from input_output.schema import EyeFlowOutputPaths  # noqa: E402
from pipeline_engine.planning.base import DatasetValue  # noqa: E402
from calculations.compute_backend import optional_cupy_backend  # noqa: E402
from pipelines.velocity_analysis.analysis.display_range import temporal_median_display_range  # noqa: E402
from pipelines.velocity_analysis.analysis.segment_maps import interpolate_velocity_maps_per_beat  # noqa: E402
from pipelines.velocity_analysis.artifacts import segment_map_video  # noqa: E402
from pipelines.velocity_analysis.artifacts.segment_map_video import (  # noqa: E402
    export_segment_velocity_map_avis,
)


class SegmentVelocityMapAviTests(unittest.TestCase):
    def test_two_movies_share_global_range_and_embed_tile_labels(self) -> None:
        schema = EyeFlowOutputPaths.active()
        artery_maps = np.full((2, 2, 2, 3, 1, 1), 2.0, dtype=np.float32)
        vein_maps = np.full((2, 2, 2, 3, 1, 1), 8.0, dtype=np.float32)
        packed = {
            schema.artery_segments.velocity_map_per_segment: DatasetValue(artery_maps),
            schema.vein_segments.velocity_map_per_segment: DatasetValue(vein_maps),
        }
        artery = SimpleNamespace(branch_ids=np.asarray([3], dtype=np.int32))
        vein = SimpleNamespace(branch_ids=np.asarray([7], dtype=np.int32))

        with tempfile.TemporaryDirectory() as temp_dir:
            output = _FakeOutput(Path(temp_dir))
            paths = export_segment_velocity_map_avis(
                output,
                artery,
                vein,
                packed,
            )

            self.assertEqual(2, len(paths))
            metadata = [_comment_metadata(Path(path).read_bytes()) for path in paths]
            self.assertEqual([[2.0, 8.0], [2.0, 8.0]], [m["velocity_range"] for m in metadata])
            self.assertEqual(["A3/R1"], [tile["label"] for tile in metadata[0]["tiles"]])
            self.assertEqual(["V7/R1"], [tile["label"] for tile in metadata[1]["tiles"]])
            self.assertTrue(all(m["fps"] == 60.0 for m in metadata))
            self.assertTrue(
                all(
                    m["velocity_range_source"] == "temporal_median_image"
                    for m in metadata
                )
            )
            self.assertEqual([3, 3], [m["source_beat_count"] for m in metadata])
            self.assertEqual([1, 1], [m["exported_beat_count"] for m in metadata])
            self.assertEqual([[0], [0]], [m["exported_beat_indexes"] for m in metadata])
            self.assertEqual([2, 2], [_avi_frame_count(Path(path)) for path in paths])
            self.assertEqual(
                "/ProcessingMoments/VelocityMapPerSegment/Artery",
                metadata[0]["velocity_map_dataset"],
            )
            self.assertEqual(
                "/ImageFeatures/Vein/Segments",
                metadata[1]["segment_dataset"],
            )
            self.assertTrue(
                all("segment_velocity_map" in Path(path).parts for path in paths)
            )


def test_generated_ranges_skip_missing_tiles_and_avoid_avi_scans(tmp_path):
    schema = EyeFlowOutputPaths.active()
    indexes = np.asarray([[0, 1], [1, 1]])
    sources = np.full((2, 9, 2, 2), np.nan, dtype=np.float32)
    sources[0, :4, 0, 0] = [1, 3, 5, 90]
    sources[0, :4, 0, 1] = [10, np.nan, 20, 30]
    sources[0, :4, 1, 1] = [np.inf, np.inf, 1, np.inf]
    sources[:, 4:] = 1_000_000  # The second beat does not set the scale.
    ranges = np.empty((2, 2, 2), dtype=np.float32)
    maps = interpolate_velocity_maps_per_beat(
        sources, [0, 4, 8], segment_indexes=indexes, radius_count=2,
        branch_count=2, video_ranges=ranges,
    )
    np.testing.assert_array_equal(ranges[0, 1], (4, 20))
    np.testing.assert_array_equal(ranges[1, 1], (np.inf, -np.inf))
    np.testing.assert_array_equal(ranges[:, 0], ((np.inf, -np.inf), (np.inf, -np.inf)))
    packed = {schema.artery_segments.velocity_map_per_segment: DatasetValue(maps)}
    artery = SimpleNamespace(branch_ids=np.asarray([4, 8]))
    baseline = export_segment_velocity_map_avis(_FakeOutput(tmp_path / "before"), artery, None, packed)
    with patch.object(segment_map_video, "_tile_median_image_range", side_effect=AssertionError("AVI read ranges")):
        cached = export_segment_velocity_map_avis(
            _FakeOutput(tmp_path / "after"), artery, None, packed,
            video_ranges={"artery": ranges},
        )
    assert len(cached) == len(baseline) == 1
    assert Path(cached[0]).read_bytes() == Path(baseline[0]).read_bytes()


def test_cuda_temporal_median_range_matches_numpy():
    backend = optional_cupy_backend()
    if backend is None:
        pytest.skip("CuPy/CUDA is unavailable")
    cupy = backend.cupy
    frames = np.asarray([
        [1, 2, 3, 4], [np.nan, 2, 4, 200], [np.nan] * 4,
        [np.inf, np.inf, 1, 2], [-np.inf, np.inf, np.nan, np.nan],
        [np.finfo(np.float32).max] * 4, [-9, -5, np.nan, np.nan],
    ], dtype=np.float32)
    for row in frames:
        expected = temporal_median_display_range(row[None, None, :], axis=2)
        actual = temporal_median_display_range(cupy.asarray(row[None, None, :]), axis=2, array_module=cupy)
        np.testing.assert_array_equal(cupy.asnumpy(actual), expected)


def _comment_metadata(contents: bytes) -> dict[str, object]:
    position = contents.index(b"ICMT")
    payload_size = struct.unpack_from("<I", contents, position + 4)[0]
    payload = contents[position + 8 : position + 8 + payload_size].rstrip(b"\x00")
    return json.loads(payload.decode("utf-8"))


def _avi_frame_count(path: Path) -> int:
    contents = path.read_bytes()
    position = contents.index(b"avih")
    fields = struct.unpack_from("<14I", contents, position + 8)
    return int(fields[4])


class _FakeOutput:
    available = True

    def __init__(self, root: Path) -> None:
        self.root = root
        self.manager = SimpleNamespace(layout=SimpleNamespace(stem="scan"))

    def path_for(self, output_type: OutputType, filename: str | None = None) -> Path:
        return self.root / output_type.value / (filename or "scan")


if __name__ == "__main__":
    unittest.main()
