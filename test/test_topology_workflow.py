"""Tests for the ordered topology workflow."""

from __future__ import annotations

import unittest
from unittest.mock import patch

import numpy as np

from calculations.topology import geometry
from calculations.topology.geometry import AnnulusGeometry
from calculations.topology.optic_disc import OpticDisc
from calculations.vessel_segments.sampling import (
    prepare_sampling_plan,
    prepare_sampling_plans,
    prepare_segment_chunks,
)


class TopologyWorkflowTests(unittest.TestCase):
    def test_vessel_plans_reuse_the_radius_grid_until_the_frame_geometry_changes(self) -> None:
        artery = np.zeros((41, 43), dtype=bool)
        artery[18:23, 5:38] = True
        vein = np.zeros_like(artery)
        vein[5:36, 19:24] = True
        disc = OpticDisc(None, (21.0, 20.0), 5.0, 5.0)
        settings = AnnulusGeometry(0.1, 0.9, 0.25, 4, ring_stride_frac=0.125)
        original_hash = hash(settings)

        with (
            patch.object(geometry, "_normalized_radius_squared", wraps=geometry._normalized_radius_squared) as grid,
            patch.object(geometry, "image_half_diagonal", wraps=geometry.image_half_diagonal) as half_diagonal,
        ):
            plans = prepare_sampling_plans(
                {"artery": artery, "vein": vein}, disc, settings, source_id="scan",
            )
            self.assertIs(plans["artery"].native.annulus_masks, plans["vein"].native.annulus_masks)
            self.assertFalse(plans["artery"].native.annulus_masks.flags.writeable)
            for plan in plans.values():
                self.assertIs(plan.native.ring_settings, settings)
                self.assertTrue(np.isfinite(plan.rotation_degrees).any())
            first = settings.radius_squared()
            self.assertFalse(first.flags.writeable)
            scale = settings.radius_scale_pixels()
            grid.assert_called_once_with(artery.shape, disc.center, scale)
            half_diagonal.assert_called_once_with(*artery.shape)
            settings.set_image(artery.shape, disc.center)
            self.assertIs(settings.radius_squared(), first)

            settings.set_image(artery.shape, (15.0, 20.0))
            self.assertEqual(grid.call_count, 1)
            self.assertEqual(settings.radius_scale_pixels(), scale)
            moved = settings.radius_squared()
            self.assertEqual(moved[20, 15], 0.0)
            self.assertGreater(first[20, 15], 0.0)
            half_diagonal.assert_called_once_with(*artery.shape)

            settings.set_image((41, 44), (15.0, 20.0))
            resized = settings.radius_squared()
            self.assertEqual(resized.shape, (41, 44))
            self.assertGreater(settings.radius_scale_pixels(), scale)
            self.assertEqual(half_diagonal.call_count, 2)
            self.assertEqual(grid.call_count, 3)
            self.assertEqual(hash(settings), original_hash)

    def test_both_transform_workflows_use_the_standard_topology(self) -> None:
        from calculations.vessel_segments.sampling.extraction import extract_segment
        from calculations.vessel_segments.sampling.transforms import (
            interpolate_segments,
            resample_rotate_segment,
        )
        vessel = np.zeros((41, 41), dtype=bool)
        vessel[18:23, 5:36] = True
        disc = np.zeros_like(vessel)
        disc[18:23, 18:23] = True
        prepared = prepare_sampling_plan(
            vessel, OpticDisc(disc, (20.0, 20.0), None, None),
            AnnulusGeometry(.1, .6, .25, 4, ring_stride_frac=.125)
        )
        cube = np.arange(2 * 41 * 41, dtype=np.float32).reshape(2, 41, 41)
        for mode in ("fused", "sequential"):
            items = list(prepare_segment_chunks(cube, prepared, transform_mode=mode))
            self.assertTrue(items)
            for item in items:
                index = (item.ring_index, item.branch_index)
                extracted = extract_segment(cube, prepared.native, *index)
                angle = float(prepared.rotation_degrees[index])
                if mode == "fused":
                    expected = resample_rotate_segment(extracted, angle, 128)
                else:
                    expected = resample_rotate_segment(
                        interpolate_segments(extracted, 128), angle, 128,
                    )
                np.testing.assert_allclose(item.rotated, expected, equal_nan=True)

    def test_velocity_and_generic_profiles_share_authoritative_topology(self) -> None:
        from calculations.vessel_segments.measurement import (
            SegmentMeasurementSettings,
            analyze_segment_profiles,
        )
        from pipelines.velocity_analysis.analysis.segments import (
            analyze_velocity_segment_profiles,
        )

        vessel = np.zeros((31, 31), dtype=bool)
        vessel[13:18, 3:28] = True
        optic_disc = OpticDisc(None, (15.0, 15.0), 6.0, 6.0)
        rings = AnnulusGeometry(0.1, 0.6, 0.25, 4, ring_stride_frac=0.125)
        prepared = prepare_sampling_plan(
            vessel,
            optic_disc,
            rings,
            window_size_percentile_kept=1.0,
        )
        topologies = {"artery": prepared}
        signal = np.ones((3, 31, 31), dtype=np.float32)

        with patch(
            "calculations.vessel_segments.measurement.runner.resolve_segment_rotations"
        ) as resolve:
            generic = analyze_segment_profiles(
                signal,
                {"artery": vessel},
                optic_disc,
                rings,
                SegmentMeasurementSettings(0.01),
                prepared_topologies=topologies,
            )["artery"]
            velocity = analyze_velocity_segment_profiles(
                signal,
                {"artery": vessel},
                optic_disc,
                rings,
                SegmentMeasurementSettings(0.01),
                prepared_topologies=topologies,
            )["artery"]

        resolve.assert_not_called()
        self.assertIs(generic.topology, prepared)
        self.assertIs(velocity.profile.topology, prepared)
        np.testing.assert_array_equal(
            generic.topology.native.branch_ids,
            velocity.profile.topology.native.branch_ids,
        )
        np.testing.assert_allclose(
            generic.topology.native.segment_centers_xy,
            velocity.profile.topology.native.segment_centers_xy,
            equal_nan=True,
        )
        np.testing.assert_allclose(
            generic.topology.rotation_degrees,
            velocity.profile.topology.rotation_degrees,
            equal_nan=True,
        )

    def test_disc_covering_radial_extent_has_no_zero_width_annuli(self):
        vessel = np.ones((11, 11), dtype=bool)
        disc = OpticDisc(None, (5.0, 5.0), 30, 30)
        geometry = disc.annulus_geometry(vessel.shape)
        prepared = prepare_sampling_plan(vessel, disc, geometry)
        self.assertEqual((0, 11, 11), prepared.native.annulus_masks.shape)
        self.assertEqual((0,), prepared.native.delta_radius.shape)
        self.assertEqual([], list(prepare_segment_chunks(
            np.ones((2, 11, 11), np.float32), prepared,
        )))


if __name__ == "__main__":
    unittest.main()
