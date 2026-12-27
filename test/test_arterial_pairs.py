"""Reviewed segment pairs preserve all six individual beat waveforms."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pytest

from calculations.arterial_channels import ArterialChannels
from calculations.topology.arterial_masks import ArterialMasks
from input_output.arterial_pairs import export_pairs
from input_output.schema.arterial_inputs import ArterialPowers, CHANNEL_UNITS, WALL_MASK
from input_output.schema.doppler_view import DV_ARTERY_MASK_PATH
from input_output.schema.eyeflow_output import EyeFlowOutputPaths
from input_output.writers.h5 import write_value_dataset
from pipelines.arterial_channels.outputs import pack_arterial_channels


ROOT = EyeFlowOutputPaths.active().arterial_channels_root


def _source(path: Path, exercise: bool, subject: int) -> None:
    beats, branches, radii = (3, 3, 2) if exercise else (2, 2, 3)
    shape = (97, beats, branches, radii)
    with h5py.File(path, "x") as source:
        source.attrs["pipeline_status"] = json.dumps({
            "shared": {"arterial_channels": "succeeded", "other_pipeline": "failed"},
        })
        values = np.arange(np.prod(shape), dtype=np.float32).reshape(shape)
        values += 100000 * subject + 10000 * exercise
        values[15, 1, 0, 1] = np.nan
        times = np.arange(beats + 1) * (75 if exercise else 90)
        signals = ArterialChannels(
            {name: values + offset for offset, name in enumerate(CHANNEL_UNITS)},
            np.arange(97) / 97, np.diff(times) / 100,
        )
        rv, left, right = (np.empty(shape[2:], dtype=object) for _ in range(3))
        coverage = np.zeros((5 if exercise else 4, 6), dtype=np.float32)
        for i in range(rv.size):
            rv.flat[i] = np.array([3*i, 3*i+1, 3*i+2])
            left.flat[i] = rv.flat[i][:1] if i else np.empty(0, dtype=int)
            right.flat[i] = rv.flat[i][-1:]
            coverage.flat[left.flat[i]] = 0.3
            coverage.flat[right.flat[i]] = 0.8
        videos = [source.create_dataset(name, shape=(times[-1]+1, *coverage.shape), dtype="f4")
                  for name in ("M0", "M2", "low", "high")]
        masks = ArterialMasks(rv, left, right, coverage, 2.0)
        fields = pack_arterial_channels(
            signals, masks,
            ArterialPowers(*videos, 0.01, 37000, 256),
            times, np.zeros(beats, dtype=bool), np.arange(branches) + 10,
        )
        for name, value in fields.items():
            write_value_dataset(source, name, value)


def _pair(folder: Path, number: int = 1) -> dict:
    rest, post = f"S{number}_rest.h5", f"S{number}_post.h5"
    _source(folder / rest, False, number)
    _source(folder / post, True, number)
    return {
        "subject_id": f"S{number}", "B1": rest, "post_squat": post,
        "reviewed": True, "matches": [[0, 1, 2, 0], [1, 2, 0, 1]],
    }


def _manifest(folder: Path, *pairs: dict) -> Path:
    path = folder / "reviewed.json"
    path.write_text(json.dumps({"subjects": pairs}), encoding="utf-8")
    return path


def test_four_subjects_keep_native_beats_and_remap_only_reviewed_segments(tmp_path: Path) -> None:
    pairs = [_pair(tmp_path, number) for number in range(1, 5)]
    manifest = _manifest(tmp_path, *pairs)
    sources = {path: path.read_bytes() for path in tmp_path.glob("*.h5")}
    destination = export_pairs(manifest, tmp_path / "cohort.h5")
    assert all(path.read_bytes() == original for path, original in sources.items())
    with h5py.File(destination, "r") as cohort:
        assert cohort.attrs["manifest_sha256"] == hashlib.sha256(manifest.read_bytes()).hexdigest()
        assert len(cohort["subjects"]) == 4
        for pair in pairs:
            subject = cohort["subjects"][pair["subject_id"]]
            assert subject.attrs["reviewed"]
            np.testing.assert_array_equal(subject["matches"], pair["matches"])
            np.testing.assert_array_equal(subject["matched_segments"], [[0, 1, 0], [0, 0, 1]])
            for condition, beats in (("B1", 2), ("post_squat", 3)):
                aligned = subject[condition]
                assert aligned.attrs["source_filename"] == pair[condition]
                assert aligned["wall_radius_px"][()] == 2.0
                assert aligned["wall_radius_px"].attrs["reference_edge"] == DV_ARTERY_MASK_PATH
                assert aligned["source_grid/wall_left_area_px2"][0, 1] == pytest.approx(0.3)
                assert aligned["source_grid/wall_right_area_px2"][0, 1] == pytest.approx(0.8)
                with h5py.File(tmp_path / pair[condition], "r") as source:
                    original = source[ROOT]
                    mask = aligned[WALL_MASK]
                    native = original[WALL_MASK]
                    assert mask.dtype == np.uint8 and mask.compression == "gzip"
                    np.testing.assert_array_equal(mask, native)
                    assert mask.attrs["original_class"] == "bool"
                    assert list(mask.attrs["dimDesc"]) == ["x", "y"]
                    assert mask.attrs["image_origin"] == "lower_left"
                    # At y=0 the right-only pixel at x=2 is discarded.
                    # Both sides of the next segment are retained.
                    np.testing.assert_array_equal(mask[:, -1], [0, 0, 0, 1, 0, 1])
                    assert np.count_nonzero(mask[()]) == 10
                    for key in native.attrs:
                        np.testing.assert_array_equal(mask.attrs[key], native.attrs[key])
                    for name in (
                        "t", "beat_duration_s", "suspected_missed_beat", "high_band_hz",
                        "spectral_rate_hz", "fft_size", "background_dilation_px",
                    ):
                        np.testing.assert_array_equal(aligned[name], original[name])
                    for name in (
                        "valid_segments", "segment_center_x_px", "branch_ids",
                        "native_branch_labels", "wall_right_pixel_count",
                        "wall_left_area_px2", "wall_right_area_px2",
                    ):
                        np.testing.assert_array_equal(aligned["source_grid"][name], original[name])
                    for name, unit in CHANNEL_UNITS.items():
                        expected = np.full((97, beats, 2, 3), np.nan, np.float32)
                        for k, r, kp, rp in pair["matches"]:
                            sk, sr = (k, r) if condition == "B1" else (kp, rp)
                            expected[:, :, k, r] = original[name][:, :, sk, sr]
                        np.testing.assert_array_equal(aligned[name], expected)
                        assert aligned[name].attrs["unit"] == unit
                        assert list(aligned[name].attrs["dimDesc"]) == list("tbkr")


@pytest.mark.parametrize("change", [
    {"reviewed": False}, {"reviewed": "true"}, {"subject_id": "../S1"},
    {"matches": []}, {"matches": [[0, 1, 2, 0], [0, 1, 0, 1]]},
    {"matches": [[0, 1, 2, 0], [1, 2, 2, 0]]}, {"matches": [[0, 1, 0, 0]]},
    {"matches": [[0, 0, 2, 0]]}, {"matches": [[0, 1, -1, 0]]},
    {"matches": [[0, 1, 3, 0]]}, {"matches": [[0, True, 2, 0]]},
])
def test_bad_second_assignment_publishes_nothing(tmp_path: Path, change: dict) -> None:
    manifest = _manifest(tmp_path, _pair(tmp_path), {**_pair(tmp_path, 2), **change})
    with pytest.raises(ValueError):
        export_pairs(manifest, tmp_path / "pairs.h5")
    assert not (tmp_path / "pairs.h5").exists()


@pytest.mark.parametrize("field", [
    "t", "wall_radius_px", "beat_duration_s", "high_band_hz", "radius_ids", "unit",
    "beat_stop_frame", "frame_interval_s", "reference_edge", WALL_MASK,
    "dimDesc", "R_I", "background_dilation_px", "fft_size", "spectral_rate_hz", "pipeline_status",
])
def test_detect_incompatible_measurements(tmp_path: Path, field: str) -> None:
    pair = _pair(tmp_path)
    manifest = _manifest(tmp_path, pair)
    with h5py.File(tmp_path / pair["post_squat"], "r+") as post:
        group = post[ROOT]
        if field in ("unit", "dimDesc"):
            group["sigma_bkg"].attrs[field] = "invalid"
        elif field == "R_I":
            del group[field]
        elif field == WALL_MASK:
            group[field][0, 0] = 2
        elif field == "pipeline_status":
            post.attrs[field] = json.dumps({"shared": {"arterial_channels": "failed"}})
        elif field == "beat_stop_frame":
            group[field][0] += 1
        elif field == "frame_interval_s":
            group[field][()] *= 2
        elif field == "wall_radius_px":
            group[field][()] = 1.3
        elif field == "reference_edge":
            del group["wall_radius_px"].attrs["reference_edge"]
        elif field in ("background_dilation_px", "fft_size", "spectral_rate_hz"):
            group[field][()] += 1
        else:
            group[field][0] = -1
    with pytest.raises(ValueError):
        export_pairs(manifest, tmp_path / "pairs.h5")
    assert not (tmp_path / "pairs.h5").exists()


def test_reject_subject_or_acquisition_reuse_and_protect_sources(tmp_path: Path) -> None:
    pair = _pair(tmp_path)
    output = tmp_path / "pairs.h5"
    with pytest.raises(ValueError, match="Duplicate subject"):
        export_pairs(_manifest(tmp_path, pair, pair), output)
    with pytest.raises(ValueError, match="Reused acquisition"):
        export_pairs(_manifest(tmp_path, pair, dict(pair, subject_id="S2")), output)
    original = tmp_path / pair["B1"]
    before = original.read_bytes()
    with pytest.raises(FileExistsError):
        export_pairs(_manifest(tmp_path, pair), original)
    assert original.read_bytes() == before


def test_missing_fft_size_rejects_pair(tmp_path: Path) -> None:
    pair = _pair(tmp_path)
    with h5py.File(tmp_path / pair["post_squat"], "r+") as post:
        del post[ROOT]["fft_size"]
    with pytest.raises(ValueError, match="fft_size"):
        export_pairs(_manifest(tmp_path, pair), tmp_path / "pairs.h5")


def test_pair_with_older_recording_preserves_the_available_mask(tmp_path: Path) -> None:
    pair = _pair(tmp_path)
    with h5py.File(tmp_path / pair["B1"], "r+") as recording:
        del recording[ROOT][WALL_MASK]
    with h5py.File(tmp_path / pair["post_squat"], "r+") as recording:
        group = recording[ROOT]
        values = group[WALL_MASK][()].astype(bool)
        del group[WALL_MASK]
        group[WALL_MASK] = values
        group[WALL_MASK].attrs["dimDesc"] = ["x", "y"]
        group[WALL_MASK].attrs["image_origin"] = "lower_left"
        group.attrs["inherited_provenance_keys"] = ["mask_source"]
        group.attrs["mask_source"] = "artery"
    destination = export_pairs(_manifest(tmp_path, pair), tmp_path / "pairs.h5")
    with h5py.File(destination) as cohort:
        subject = cohort["subjects/S1"]
        assert WALL_MASK not in subject["B1"]
        mask = subject["post_squat"][WALL_MASK]
        np.testing.assert_array_equal(mask, values)
        assert mask.attrs["mask_source"] == "artery"
        assert mask.attrs["original_class"] == "bool"
