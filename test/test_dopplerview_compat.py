"""Compatibility tests for DopplerView exports consumed by EyeFlow."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from app_settings import UserSettings
from input_output.schema import DopplerViewSource, HolodopplerSource
from pipeline_engine.context import RawH5SourceReader
from pipelines.velocity_analysis.sources import (
    VelocityAnalysisSources,
)


class DopplerViewCompatibilityTests(unittest.TestCase):
    def test_missing_analysis_is_allowed_and_spatial_masks_align_to_hd(self) -> None:
        artery_raw = np.array(
            [[1, 0], [0, 0], [1, 1], [0, 1]],
            dtype=bool,
        )
        vein_raw = ~artery_raw

        with self._source_pair() as (hd_source, dv_source):
            self._write_hd(hd_source)
            with h5py.File(dv_source, "w") as dv:
                self._write_segmentation(dv, artery_raw, vein_raw)

            source_data = self._load_sources(hd_source, dv_source)

        self.assertFalse(hasattr(source_data, "velocity_analysis"))
        source = source_data.source
        np.testing.assert_array_equal(source.segmentation.vessels.artery, artery_raw.T)
        np.testing.assert_array_equal(source.segmentation.vessels.vein, vein_raw.T)
        expected_optic_disc_mask = np.zeros_like(artery_raw)
        expected_optic_disc_mask[1:3, 0] = True
        np.testing.assert_array_equal(
            source.segmentation.optic_disc.mask,
            expected_optic_disc_mask.T,
        )
        self.assertEqual(source.segmentation.optic_disc.center, (2.0, 1.0))
        self.assertAlmostEqual(1.921 / 3.0, source_data.profile_settings.pixel_size_mm)
        self.assertTrue(source_data.provenance["dv_spatial_axes_swapped_to_match_hd"])
        self.assertTrue(source_data.provenance["has_optic_disc_mask"])

    def test_missing_optic_disc_uses_centered_physical_fallback(self) -> None:
        artery_raw = np.zeros((4, 2), dtype=bool)
        vein_raw = ~artery_raw
        with self._source_pair() as (hd_source, dv_source):
            self._write_hd(hd_source)
            with h5py.File(dv_source, "w") as dv:
                retina = dv.create_group("segmentation/Retina")
                retina.create_dataset("artery_mask", data=artery_raw)
                retina.create_dataset("vein_mask", data=vein_raw)

            source_data = self._load_sources(hd_source, dv_source)

        disc = source_data.source.segmentation.optic_disc
        vessels = source_data.source.segmentation.vessels
        self.assertTrue(disc.is_fallback)
        self.assertEqual((2.0, 1.0), disc.center)
        self.assertAlmostEqual(1.921 / 0.02, disc.width)
        self.assertAlmostEqual(1.921 / 0.02, disc.height)
        self.assertAlmostEqual(0.02, source_data.profile_settings.pixel_size_mm)
        self.assertEqual((2, 4), disc.mask.shape)
        self.assertTrue(np.all(disc.mask))
        self.assertFalse(np.any(vessels.vein))
        np.testing.assert_array_equal(
            vessels.velocity_background,
            vein_raw.T,
        )

    def test_missing_optic_disc_and_hd_pitch_fail_source_loading(self) -> None:
        with self._source_pair() as (hd_source, dv_source):
            self._write_hd(hd_source, pixel_pitch=None)
            with h5py.File(dv_source, "w") as dv:
                dv.create_dataset("segmentation/Retina/artery_mask", data=np.zeros((2, 4), bool))
                dv.create_dataset("segmentation/Retina/vein_mask", data=np.zeros((2, 4), bool))

            with self.assertRaisesRegex(KeyError, "pixel_pitch"):
                self._load_sources(hd_source, dv_source)

    def test_hd_pixel_pitch_has_no_legacy_fallback_and_must_be_isotropic(self) -> None:
        with self._source_pair() as (hd_source, _):
            self._write_hd(hd_source)
            with h5py.File(hd_source, "a") as hd:
                del hd["HD_parameters"]
            with h5py.File(hd_source, "r") as hd:
                source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
                with self.assertRaisesRegex(KeyError, "HD_parameters"):
                    source.pixel_pitch()

        with self._source_pair() as (hd_source, _):
            self._write_hd(hd_source)
            with h5py.File(hd_source, "a") as hd:
                del hd["HD_parameters"]
                hd.create_dataset(
                    "HD_parameters",
                    data=json.dumps({"pixel_pitch": [20e-6, 21e-6], "pixel_pitch_order": "xy"}),
                )
            with h5py.File(hd_source, "r") as hd:
                source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
                pitch = source.pixel_pitch()
                self.assertEqual((20e-6, 21e-6), pitch.xy_m)
                with self.assertRaisesRegex(ValueError, "approximately equal"):
                    _ = pitch.isotropic_m

    def test_hd_camera_pitch_defaults_to_yx_and_rejects_unknown_order(self) -> None:
        for extra in ({}, {"pixel_pitch_order": "yx"}, {"pixel_pitch_order": "other"}):
            with self.subTest(extra=extra), self._source_pair() as (hd_path, _):
                with h5py.File(hd_path, "w") as hd:
                    hd["HD_parameters"] = json.dumps({"pixel_pitch": [6e-6, 4e-6], **extra})
                    source = HolodopplerSource(RawH5SourceReader(h5file=hd, label="HD"))
                    if extra.get("pixel_pitch_order") == "other":
                        with self.assertRaisesRegex(ValueError, "pixel_pitch_order"):
                            source.pixel_pitch()
                    else:
                        pitch = source.pixel_pitch()
                        self.assertEqual(pitch.xy_m, (4e-6, 6e-6))
                        self.assertEqual(pitch.hd_axis_order, extra.get("pixel_pitch_order"))

    def test_velocity_analysis_uses_one_coherent_raw_moment_mode(
        self,
    ) -> None:
        with self._source_pair() as (hd_source, dv_source):
            self._write_hd(hd_source)
            with h5py.File(hd_source, "a") as hd:
                hd.create_dataset(
                    "moment0ff",
                    data=np.full((3, 2, 4), 7.0, dtype=np.float32),
                )
                hd.create_dataset(
                    "moment2ff",
                    data=np.full((3, 2, 4), 9.0, dtype=np.float32),
                )
            with h5py.File(dv_source, "w") as dv:
                self._write_segmentation(
                    dv,
                    np.zeros((2, 4), dtype=bool),
                    np.ones((2, 4), dtype=bool),
                )
            with h5py.File(hd_source, "r") as hd:
                source = HolodopplerSource(
                    RawH5SourceReader(h5file=hd, label="HD"),
                )
                moment0, moment2 = source.moment0(), source.moment2()
                selected_moment0 = np.asarray(moment0)
                selected_moment2 = np.asarray(moment2)

        np.testing.assert_array_equal(
            selected_moment0,
            np.ones((3, 2, 4), dtype=np.float32),
        )
        np.testing.assert_array_equal(
            selected_moment2,
            np.ones((3, 2, 4), dtype=np.float32),
        )

    def test_profile_settings_prefer_hd_pitch_with_optic_disc_fallback(self) -> None:
        artery = np.zeros((2, 4), dtype=bool)
        vein = ~artery
        for hd_pitch, use_mask, pitch_source in (
            ([20e-6, 20e-6], False, "hd"),
            (None, False, "hd"),
            (None, True, "hd"),
            ([20e-6, 20e-6], False, "optic_disc"),
            ([20e-6, 21e-6], True, "optic_disc"),
        ):
            with self.subTest(hd_pitch=hd_pitch, use_mask=use_mask), self._source_pair() as (
                hd_source, dv_source,
            ):
                self._write_hd(hd_source, pixel_pitch=hd_pitch)
                with h5py.File(dv_source, "w") as dv:
                    self._write_segmentation(dv, artery, vein)
                    if use_mask:
                        disc = dv["segmentation/OpticDisc"]
                        del disc["height"]
                        disc["mask"][:, :1] = True

                with UserSettings(values={"pixel_pitch_source": pitch_source}).activate():
                    source_data = self._load_sources(
                        hd_source, dv_source,
                        dv_config={"VelocityEstimation": {"LocalBackgroundDist": "legacy"}},
                    )

                cross_section = source_data.profile_settings
                expected_height_pixels = 2 if use_mask else 4
                expected_pitch_mm = (
                    hd_pitch[0] * 1e3 if hd_pitch and pitch_source == "hd"
                    else 1.921 / expected_height_pixels
                )
                self.assertAlmostEqual(expected_pitch_mm, cross_section.pixel_size_mm)
                np.testing.assert_allclose(
                    source_data.source.pixel_pitch.xy_m,
                    [expected_pitch_mm * 1e-3] * 2,
                )
                self.assertEqual(512.0, cross_section.working_memory_mb)
                self.assertEqual(0.95, cross_section.submask_size_percentile_kept)

    @staticmethod
    def _write_hd(path: Path, *, pixel_pitch=(20e-6, 20e-6)) -> None:
        parameters = {"sampling_freq": 100.0, "batch_stride": 10.0}
        if pixel_pitch is not None:
            parameters["pixel_pitch"] = pixel_pitch
        with h5py.File(path, "w") as hd:
            hd.create_dataset("moment0", data=np.ones((3, 2, 4), dtype=np.float32))
            hd.create_dataset("moment2", data=np.ones((3, 2, 4), dtype=np.float32))
            hd.create_dataset(
                "HD_parameters",
                data=json.dumps(parameters),
            )

    @staticmethod
    def _write_segmentation(
        h5: h5py.File,
        artery_mask: np.ndarray,
        vein_mask: np.ndarray,
    ) -> None:
        retina = h5.create_group("segmentation/Retina")
        retina.create_dataset("artery_mask", data=artery_mask)
        retina.create_dataset("vein_mask", data=vein_mask)
        retina.create_dataset(
            "labeled_vessels",
            data=np.arange(artery_mask.size, dtype=np.int32).reshape(artery_mask.shape),
        )
        optic_disc = h5.create_group("segmentation/OpticDisc")
        optic_disc_mask = np.zeros_like(artery_mask)
        optic_disc_mask[1:3, 0] = True
        optic_disc.create_dataset("mask", data=optic_disc_mask)
        optic_disc.create_dataset("center", data=np.asarray([1.0, 2.0], dtype=np.float32))
        optic_disc.create_dataset("width", data=np.float32(3.0))
        optic_disc.create_dataset("height", data=np.float32(4.0))

    @staticmethod
    def _load_sources(
        hd_path: Path,
        dv_path: Path,
        *,
        hd_config: dict[str, object] | None = None,
        dv_config: dict[str, object] | None = None,
    ):
        hd_file = h5py.File(hd_path, "r")
        dv_file = h5py.File(dv_path, "r")
        try:
            sources = VelocityAnalysisSources(
                hd=HolodopplerSource(
                    RawH5SourceReader(h5file=hd_file, label="HD"),
                    hd_config,
                ),
                dv=DopplerViewSource(
                    RawH5SourceReader(h5file=dv_file, label="DV"),
                    dv_config,
                ),
            )
            return sources.load()
        finally:
            hd_file.close()
            dv_file.close()

    @staticmethod
    def _source_pair():
        class _SourcePair:
            def __enter__(self):
                self.tmp = tempfile.TemporaryDirectory()
                root = Path(self.tmp.name)
                return root / "sample_HD.h5", root / "sample_DV.h5"

            def __exit__(self, exc_type, exc, tb):
                self.tmp.cleanup()

        return _SourcePair()


if __name__ == "__main__":
    unittest.main()
