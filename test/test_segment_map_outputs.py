"""Tests for rotated per-segment velocity-map and mask outputs."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import h5py
import numpy as np

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from calculations.math import interpft_real  # noqa: E402
from calculations.vessel_segments.measurement import CompactSegmentMaps  # noqa: E402
from input_output.schema import EyeFlowOutputPaths  # noqa: E402
from input_output.writers.h5 import write_value_dataset  # noqa: E402
from pipelines.velocity_analysis.analysis import segment_maps  # noqa: E402
from pipelines.velocity_analysis.analysis.segment_maps import (  # noqa: E402
    _segment_map_worker_count,
    interpolate_velocity_maps_per_beat,
    prepare_segment_velocity_maps_per_beat,
)
from pipelines.velocity_analysis.outputs.segment_maps import pack_segment_map_outputs  # noqa: E402
from pipelines.topology_core.outputs import pack_rotated_segment_masks


class SegmentMapOutputTests(unittest.TestCase):
    def test_map_interpolation_matches_scalar_interpft(self) -> None:
        maps = np.arange(1 * 1 * 6 * 2 * 3, dtype=np.float32).reshape(
            1,
            1,
            6,
            2,
            3,
        )
        boundaries = np.asarray([0, 2, 5], dtype=np.int32)

        allocated = []
        def allocate(shape):
            output = np.empty(shape, dtype=np.float32)
            allocated.append(output)
            return output
        actual = interpolate_velocity_maps_per_beat(maps, boundaries, array_allocator=allocate)
        self.assertIs(actual, allocated[0])
        expected = interpft_real(maps[0, 0, 0:3, 1, 2], 5)[:-1]

        self.assertEqual((3, 2, 4, 2, 1, 1), actual.shape)
        np.testing.assert_allclose(actual[2, 1, :, 0, 0, 0], expected, rtol=1e-6)

    def test_threaded_segments_match_scalar_interpft(self) -> None:
        maps = np.arange(2 * 3 * 8 * 2 * 3, dtype=np.float32).reshape(
            2,
            3,
            8,
            2,
            3,
        )
        maps[1, 2, :, 0, 1] = np.nan
        boundaries = np.asarray([0, 3, 7], dtype=np.int32)

        actual = interpolate_velocity_maps_per_beat(maps, boundaries)

        self.assertEqual((3, 2, 4, 2, 3, 2), actual.shape)
        for radius_index in range(2):
            for branch_index in range(3):
                for beat_index, (start, stop) in enumerate(((0, 4), (3, 8))):
                    for y_index in range(2):
                        for x_index in range(3):
                            expected = interpft_real(
                                maps[
                                    radius_index,
                                    branch_index,
                                    start:stop,
                                    y_index,
                                    x_index,
                                ],
                                5,
                            )[:-1]
                            np.testing.assert_allclose(
                                actual[
                                    x_index,
                                    y_index,
                                    :,
                                    beat_index,
                                    branch_index,
                                    radius_index,
                                ],
                                expected,
                                rtol=1e-6,
                                equal_nan=True,
                            )

    def test_compact_maps_expand_only_indexed_valid_segments(self) -> None:
        maps = np.arange(2 * 6 * 2 * 3, dtype=np.float32).reshape(
            2,
            6,
            2,
            3,
        )
        indexes = np.asarray([[0, 1], [1, 0]], dtype=np.int32)

        actual = interpolate_velocity_maps_per_beat(
            maps,
            np.asarray([0, 2, 5], dtype=np.int32),
            segment_indexes=indexes,
            radius_count=2,
            branch_count=2,
        )

        self.assertEqual((3, 2, 4, 2, 2, 2), actual.shape)
        self.assertTrue(np.all(np.isnan(actual[..., 0, 0])))
        self.assertTrue(np.all(np.isnan(actual[..., 1, 1])))
        expected = interpft_real(maps[0, 0:3, 1, 2], 5)[:-1]
        np.testing.assert_allclose(actual[2, 1, :, 0, 1, 0], expected)

    def test_segment_worker_count_honors_parallel_job_cap(self) -> None:
        with patch(
            "pipelines.velocity_analysis.analysis.segment_maps.cap_parallel_jobs",
            return_value=4,
        ) as capped:
            self.assertEqual(1, _segment_map_worker_count(0))
            self.assertEqual(1, _segment_map_worker_count(1))
            self.assertEqual(3, _segment_map_worker_count(3))
            self.assertEqual(4, _segment_map_worker_count(20))

        capped.assert_called_with(8)

    def test_buffered_gpu_columns_write_each_beat_once(self) -> None:
        maps = np.arange(21 * 2 * 6, dtype=np.float32).reshape(1, 1, 21, 2, 6)
        maps[0, 0, 4:8, 0, 2] = np.nan
        boundaries = np.array([2, 7, 12, 18])
        expected = interpolate_velocity_maps_per_beat(maps, boundaries)

        class Backing:
            def __init__(self):
                self.values = np.empty_like(expected)
                self.writes = []

            def __setitem__(self, key, value):
                raise AssertionError("Expected a complete block write")

            def write_aligned_block(self, key, value):
                self.writes.append(key)
                self.values[key] = value

        backing = Backing()
        with (
            patch.object(np, "asnumpy", np.asarray, create=True),
            patch.object(segment_maps, "_GPU_INTERPOLATION_SCRATCH_BYTES", 3000),
            patch.object(segment_maps, "_HOST_INTERPOLATION_OUTPUT_BYTES", 768),
        ):
            bounds = segment_maps._interpolate_segment_gpu(
                maps, boundaries, 8, backing, 0, 0, np, source_index=(0, 0),
                collect_video_range=True,
            )

        assert backing.writes == [
            (slice(None), slice(None), slice(None), beat, 0, 0)
            for beat in range(3)
        ]
        np.testing.assert_array_equal(backing.values, expected)
        frames = expected[:, :, :, 0, 0, 0].reshape(-1, 8)
        median_image = np.nanmedian(frames[np.isfinite(frames).any(axis=1)], axis=1)
        np.testing.assert_array_equal(bounds, (np.nanmin(median_image), np.nanmax(median_image)))

    def test_h5_outputs_have_requested_paths_shapes_and_types(self) -> None:
        artery = _segments(radius_count=2, branch_count=1)
        vein = _segments(radius_count=2, branch_count=0)
        artery_maps, vein_maps = prepare_segment_velocity_maps_per_beat(
            artery,
            vein,
            np.asarray([0, 2, 5], dtype=np.int32),
        )
        metrics = pack_segment_map_outputs(
            artery,
            vein,
            artery_maps,
            vein_maps,
        )
        metrics.update(pack_rotated_segment_masks({
            "artery": artery.profile.topology, "vein": vein.profile.topology,
        }))
        schema = EyeFlowOutputPaths.active()

        self.assertEqual(4, len(metrics))
        self.assertEqual(
            "ProcessingMoments/VelocityMapPerSegment/Artery",
            schema.artery_segments.velocity_map_per_segment,
        )
        self.assertEqual(
            "ProcessingMoments/VelocityMapPerSegment/Vein",
            schema.vein_segments.velocity_map_per_segment,
        )
        self.assertEqual(
            "ImageFeatures/Artery/Segments",
            schema.artery_segments.segments,
        )
        self.assertEqual(
            "ImageFeatures/Vein/Segments",
            schema.vein_segments.segments,
        )

        with h5py.File("segment_maps.h5", "w", driver="core", backing_store=False) as h5:
            for path, value in metrics.items():
                write_value_dataset(h5, path, value)

            artery_maps = h5[schema.artery_segments.velocity_map_per_segment]
            artery_masks = h5[schema.artery_segments.segments]
            vein_maps = h5[schema.vein_segments.velocity_map_per_segment]
            vein_masks = h5[schema.vein_segments.segments]

            self.assertEqual((4, 3, 4, 2, 1, 2), artery_maps.shape)
            self.assertEqual((4, 3, 1, 2), artery_masks.shape)
            self.assertEqual((4, 3, 4, 2, 0, 2), vein_maps.shape)
            self.assertEqual((4, 3, 0, 2), vein_masks.shape)
            self.assertEqual(
                ["x", "y", "time", "beat", "branch", "radius"],
                list(artery_maps.attrs["dimDesc"]),
            )
            self.assertEqual(
                ["x", "y", "branch", "radius"],
                list(artery_masks.attrs["dimDesc"]),
            )
            self.assertEqual(np.bool_, artery_masks.dtype)
            self.assertEqual("gzip", artery_maps.compression)
            self.assertEqual(4, artery_maps.compression_opts)
            self.assertEqual((4, 3, 4, 1, 1, 1), artery_maps.chunks)


def _segments(*, radius_count: int, branch_count: int):
    dense_maps = np.arange(
        radius_count * branch_count * 6 * 3 * 4,
        dtype=np.float32,
    ).reshape(radius_count, branch_count, 6, 3, 4)
    indexes = np.asarray(
        [
            (radius_index, branch_index)
            for radius_index in range(radius_count)
            for branch_index in range(branch_count)
        ],
        dtype=np.int32,
    ).reshape((-1, 2))
    maps = dense_maps.reshape((-1, 6, 3, 4))
    masks = np.zeros((radius_count, branch_count, 3, 4), dtype=bool)
    masks[..., 1:, 1:3] = True
    retained = CompactSegmentMaps(maps, indexes)
    profile = SimpleNamespace(
        maps=retained,
        segment_shape=(radius_count, branch_count),
        topology=SimpleNamespace(rotated_masks=masks),
        require_maps=lambda: retained,
    )
    return SimpleNamespace(profile=profile)


if __name__ == "__main__":
    unittest.main()
