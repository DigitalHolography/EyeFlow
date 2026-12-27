"""Reviewed segment pairs preserve all six individual beat waveforms."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pytest

from calculations.arterial_channels import VesselChannels
from calculations.topology.arterial_masks import SegmentQC, VesselMasks
from input_output.arterial_pairs import export_pairs
from input_output.schema.arterial_inputs import ArterialPowers, CHANNEL_METHODS, CHANNEL_UNITS, WALL_MASK
from input_output.schema.arterial_pairs import LEGACY_ARTERIAL_ROOT
from input_output.schema.doppler_view import DV_ARTERY_MASK_PATH, DV_VEIN_MASK_PATH
from input_output.schema.eyeflow_output import EyeFlowOutputPaths
from input_output.writers.h5 import write_value_dataset
from pipelines.arterial_channels.outputs import pack_vessel_channels


PATHS = EyeFlowOutputPaths.active()
ROOT = PATHS.vessel_channels_root("doppler_moments", "artery")
BAND_ROOT = PATHS.vessel_channels_root("frequency_bands", "artery")
QC_UNITS = {"vessel_width_px": "px", "wall_area_fraction": "1", "core_area_px2": "px^2"}


def _signals(raw: dict[str, np.ndarray], times: np.ndarray) -> VesselChannels:
    """Give the other representations distinct values to detect accidental pairing."""
    frames = int(times[-1]) + 1
    return VesselChannels(
        raw, np.arange(97) / 97, np.diff(times) / 100,
        continuous={k: np.full((frames, *v.shape[2:]), 3, np.float32) for k, v in raw.items()},
        global_continuous={k: np.full(frames, 7, np.float32) for k in raw},
        global_per_beat={k: np.full(v.shape[:2], 7, np.float32) for k, v in raw.items()},
    )


def _source(path: Path, exercise: bool, subject: int, *, include_vein: bool = False) -> None:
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
        signals = _signals(
            {name: values + offset for offset, name in enumerate(CHANNEL_UNITS)},
            times,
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
        powers = ArterialPowers(*videos, 0.01, 37000, 256)
        missed = np.zeros(beats, dtype=bool)
        width = np.arange(rv.size, dtype=np.float32).reshape(rv.shape) + 4 + exercise
        width[0, 0] = np.nan  # Unsampled support remains missing in the source grid.
        qc = SegmentQC(width, 2 / width, width - 2)
        fields = pack_vessel_channels(
            signals, VesselMasks(rv, left, right, coverage, 1.0, qc), powers,
            times, missed, np.arange(branches) + 10, vessel="artery", harmonics=12,
        )
        if include_vein:
            # A different (k,r) grid, branch labels and values in the same file.
            venous = _signals(
                {k: v.swapaxes(2, 3) + 50000 for k, v in signals.per_beat.items()},
                times,
            )
            vein_width = width.T + 3
            vein_qc = SegmentQC(vein_width, 2 / vein_width, vein_width - 2)
            fields.update(pack_vessel_channels(
                venous, VesselMasks(rv.T, left.T, right.T, coverage, 1.0, vein_qc), powers,
                times, missed, np.arange(radii) + 20, vessel="vein", harmonics=12,
            ))
        for name, value in fields.items():
            write_value_dataset(source, name, value)


def _pair(folder: Path, number: int = 1, *, include_vein: bool = False) -> dict:
    rest, post = f"S{number}_rest.h5", f"S{number}_post.h5"
    _source(folder / rest, False, number, include_vein=include_vein)
    _source(folder / post, True, number, include_vein=include_vein)
    return {
        "subject_id": f"S{number}", "B1": rest, "post_squat": post,
        "reviewed": True, "matches": [[0, 1, 2, 0], [1, 2, 0, 1]],
    }


def _manifest(folder: Path, *pairs: dict, vessel: str | None = None) -> Path:
    path = folder / f"reviewed-{vessel or 'default'}.json"
    manifest = {"subjects": pairs} if vessel is None else {"subjects": pairs, "vessel": vessel}
    path.write_text(json.dumps(manifest), encoding="utf-8")
    return path


def test_four_subjects_keep_native_beats_and_remap_only_reviewed_segments(tmp_path: Path) -> None:
    pairs = [_pair(tmp_path, number) for number in range(1, 5)]
    manifest = _manifest(tmp_path, *pairs)
    sources = {path: path.read_bytes() for path in tmp_path.glob("*.h5")}
    destination = export_pairs(manifest, tmp_path / "cohort.h5")
    assert all(path.read_bytes() == original for path, original in sources.items())
    with h5py.File(destination, "r") as cohort:
        assert cohort.attrs["manifest_sha256"] == hashlib.sha256(manifest.read_bytes()).hexdigest()
        assert cohort.attrs["vessel"] == "artery"
        assert cohort.attrs["schema"] == "eyeflow_arterial_pairs_v1"
        assert len(cohort["subjects"]) == 4
        for pair in pairs:
            subject = cohort["subjects"][pair["subject_id"]]
            assert subject.attrs["reviewed"]
            np.testing.assert_array_equal(subject["matches"], pair["matches"])
            np.testing.assert_array_equal(subject["matched_segments"], [[0, 1, 0], [0, 0, 1]])
            for condition, beats in (("B1", 2), ("post_squat", 3)):
                aligned = subject[condition]
                assert aligned.attrs["source_filename"] == pair[condition]
                assert aligned["wall_radius_px"][()] == 1.0
                assert aligned["background_dilation_px"][()] == 2.0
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
                            root = PATHS.vessel_channels_root(CHANNEL_METHODS[name], "artery")
                            expected[:, :, k, r] = source[root][name][:, :, sk, sr]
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
    "dimDesc", "R_W", "background_dilation_px", "fft_size", "spectral_rate_hz", "pipeline_status",
])
def test_detect_incompatible_measurements(tmp_path: Path, field: str) -> None:
    pair = _pair(tmp_path)
    manifest = _manifest(tmp_path, pair)
    with h5py.File(tmp_path / pair["post_squat"], "r+") as post:
        group = post[ROOT]
        if field in ("unit", "dimDesc"):
            group["sigma_bkg"].attrs[field] = "invalid"
        elif field == "R_W":
            del post[BAND_ROOT][field]
        elif field == WALL_MASK:
            group[field][0, 0] = 2
            post[BAND_ROOT][field][0, 0] = 2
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


def _make_legacy(recording: h5py.File, *, keep_split: bool = False) -> h5py.Group:
    legacy = recording.create_group(LEGACY_ARTERIAL_ROOT)
    for name in recording[ROOT]:
        legacy[name] = recording[ROOT][name]
    for name in ("R", "R_W", "R_bkg"):
        legacy[name] = recording[BAND_ROOT][name]
    if not keep_split:
        del recording[ROOT], recording[BAND_ROOT]
        for name in CHANNEL_UNITS:
            del legacy[name].attrs["vessel"]
    return legacy


@pytest.mark.parametrize("legacy_layout", [False, True])
def test_pair_reads_earlier_inner_strips_and_writes_only_wall_channels(
    tmp_path: Path, legacy_layout: bool,
) -> None:
    pair = _pair(tmp_path)
    with h5py.File(tmp_path / pair["B1"], "r+") as recording:
        if legacy_layout:
            moments = bands = _make_legacy(recording)
        else:
            moments, bands = recording[ROOT], recording[BAND_ROOT]
        expected = {}
        for prefix, group in (("sigma", moments), ("R", bands)):
            name = prefix + "_W"
            expected[name] = group[name][()]
            group.move(name, prefix + "_I")

    destination = export_pairs(_manifest(tmp_path, pair), tmp_path / "pairs.h5")
    with h5py.File(destination) as cohort:
        rest = cohort["subjects/S1/B1"]
        assert {key for key in rest if key.partition("_")[0] in {"sigma", "R"}} == {
            "sigma", "sigma_W", "sigma_bkg", "R", "R_W", "R_bkg",
        }
        for name, values in expected.items():
            for k, r, _, _ in pair["matches"]:
                np.testing.assert_array_equal(rest[name][:, :, k, r], values[:, :, k, r])


def test_pair_with_older_recording_preserves_the_available_mask(tmp_path: Path) -> None:
    pair = _pair(tmp_path)
    with h5py.File(tmp_path / pair["B1"], "r+") as recording:
        del _make_legacy(recording)[WALL_MASK]
    with h5py.File(tmp_path / pair["post_squat"], "r+") as recording:
        group = _make_legacy(recording)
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


def test_legacy_and_split_recordings_with_matching_historical_wall_radius(tmp_path: Path) -> None:
    pair = _pair(tmp_path)
    for condition in ("B1", "post_squat"):
        with h5py.File(tmp_path / pair[condition], "r+") as recording:
            groups = (recording[ROOT], recording[BAND_ROOT])
            if condition == "B1":
                groups = (_make_legacy(recording),)
            for group in groups:
                group["wall_radius_px"][()] = 2
                group[WALL_MASK].attrs["radius_pixels"] = 2
                for field in QC_UNITS:
                    del group[field]
    destination = export_pairs(_manifest(tmp_path, pair), tmp_path / "pairs.h5")
    with h5py.File(destination) as cohort:
        for condition in ("B1", "post_squat"):
            aligned = cohort["subjects/S1"][condition]
            assert aligned["wall_radius_px"][()] == 2
            assert QC_UNITS.keys().isdisjoint(aligned["source_grid"])


def test_reject_one_and_two_pixel_wall_comparison(tmp_path: Path) -> None:
    pair = _pair(tmp_path)
    with h5py.File(tmp_path / pair["post_squat"], "r+") as recording:
        for root in (ROOT, BAND_ROOT):
            recording[root]["wall_radius_px"][()] = 2
            recording[root][WALL_MASK].attrs["radius_pixels"] = 2
    with pytest.raises(ValueError, match="different wall_radius_px"):
        export_pairs(_manifest(tmp_path, pair), tmp_path / "pairs.h5")
    assert not (tmp_path / "pairs.h5").exists()


@pytest.mark.parametrize("error", ["shape", "unit", "dimDesc"])
def test_matching_methods_cannot_hide_invalid_segment_qc(tmp_path: Path, error: str) -> None:
    pair = _pair(tmp_path)
    with h5py.File(tmp_path / pair["B1"], "r+") as recording:
        for root in (ROOT, BAND_ROOT):
            group = recording[root]
            field = group["vessel_width_px"]
            if error == "shape":
                del group["vessel_width_px"]
                transposed = group.create_dataset("vessel_width_px", data=field[()].T)
                transposed.attrs.update(field.attrs)
            else:
                field.attrs[error] = "mm" if error == "unit" else ["r", "k"]
    with pytest.raises(ValueError, match="vessel_width_px"):
        export_pairs(_manifest(tmp_path, pair), tmp_path / "pairs.h5")


def test_separate_artery_and_vein_reviews_of_the_same_recordings(tmp_path: Path) -> None:
    artery = _pair(tmp_path, include_vein=True)
    vein = {**artery, "matches": [[2, 1, 1, 2], [1, 0, 0, 2]]}
    for vessel, pair in (("artery", artery), ("vein", vein)):
        manifest = _manifest(tmp_path, pair, vessel=vessel)
        destination = export_pairs(manifest, tmp_path / f"{vessel}.h5")
        with h5py.File(destination) as result:
            assert result.attrs["vessel"] == vessel
            assert result.attrs["schema"] == (
                "eyeflow_arterial_pairs_v1" if vessel == "artery" else "eyeflow_venous_pairs_v1"
            )
            subject = result["subjects/S1"]
            grid = (2, 3) if vessel == "artery" else (3, 2)
            assert subject["matched_segments"].shape == grid
            np.testing.assert_array_equal(subject["matches"], pair["matches"])
            for condition in ("B1", "post_squat"):
                aligned = subject[condition]
                assert not ({"Continuous", "Filtered", "BandLimited", "Global"} & set(aligned))
                edge = DV_ARTERY_MASK_PATH if vessel == "artery" else DV_VEIN_MASK_PATH
                assert aligned["wall_radius_px"].attrs["reference_edge"] == edge
                mask = getattr(PATHS.segmentation, vessel).mask
                assert aligned[WALL_MASK].attrs["source"] == f"/{mask}"
                with h5py.File(tmp_path / pair[condition]) as original:
                    native = original[PATHS.vessel_channels_root("doppler_moments", vessel)]
                    for name, unit in QC_UNITS.items():
                        copied = aligned["source_grid"][name]
                        assert copied.shape == native["valid_segments"].shape
                        assert list(copied.attrs["dimDesc"]) == ["k", "r"]
                        assert copied.attrs["unit"] == unit
                        np.testing.assert_array_equal(copied, native[name])
                        for key, value in native[name].attrs.items():
                            np.testing.assert_array_equal(copied.attrs[key], value)
                    for name, method in CHANNEL_METHODS.items():
                        group = original[PATHS.vessel_channels_root(method, vessel)]
                        assert aligned[name].attrs["vessel"] == vessel
                        for k, r, kp, rp in pair["matches"]:
                            sk, sr = (k, r) if condition == "B1" else (kp, rp)
                            np.testing.assert_array_equal(
                                aligned[name][:, :, k, r], group[name][:, :, sk, sr],
                            )


@pytest.mark.parametrize("field", [
    "t", "beat_duration_s", "beat_start_frame", "spectral_rate_hz", "branch_ids",
    "native_branch_labels", "valid_segments", "segment_center_x_px", WALL_MASK, *QC_UNITS,
])
def test_split_groups_must_share_identical_coordinates_and_support(tmp_path, field):
    pair = _pair(tmp_path)
    with h5py.File(tmp_path / pair["post_squat"], "r+") as recording:
        group = recording[BAND_ROOT]
        index = (-1,) * group[field].ndim
        group[field][index] += 1
    with pytest.raises(ValueError, match=f"disagree on {field}"):
        export_pairs(_manifest(tmp_path, pair), tmp_path / "pairs.h5")


def test_equal_mask_bytes_with_different_image_origins_are_rejected(tmp_path: Path) -> None:
    pair = _pair(tmp_path)
    with h5py.File(tmp_path / pair["B1"], "r+") as recording:
        recording[BAND_ROOT][WALL_MASK].attrs["image_origin"] = "upper_left"
    with pytest.raises(ValueError, match="wall_mask.image_origin"):
        export_pairs(_manifest(tmp_path, pair), tmp_path / "pairs.h5")


@pytest.mark.parametrize("field", ["reference_edge", "source", "vessel"])
def test_consistently_misidentified_vein_inputs_are_rejected(tmp_path, field):
    pair = _pair(tmp_path, include_vein=True)
    for condition in ("B1", "post_squat"):
        with h5py.File(tmp_path / pair[condition], "r+") as recording:
            for method in ("doppler_moments", "frequency_bands"):
                group = recording[PATHS.vessel_channels_root(method, "vein")]
                if field == "reference_edge":
                    group["wall_radius_px"].attrs[field] = DV_ARTERY_MASK_PATH
                elif field == "source":
                    group[WALL_MASK].attrs[field] = f"/{PATHS.segmentation.artery.mask}"
                else:
                    name = "sigma" if method == "doppler_moments" else "R"
                    group[name].attrs[field] = "artery"
    with pytest.raises(ValueError, match="vein"):
        export_pairs(_manifest(tmp_path, pair, vessel="vein"), tmp_path / "pairs.h5")


def test_no_fallback_to_artery_for_veins_or_to_legacy_for_partial_split(tmp_path):
    pair = _pair(tmp_path)
    with h5py.File(tmp_path / pair["B1"], "r+") as recording:
        _make_legacy(recording, keep_split=True)
        del recording[BAND_ROOT]
    for vessel in ("vein", "artery"):
        with pytest.raises(ValueError, match=f"Expected {vessel} channels at both"):
            export_pairs(_manifest(tmp_path, pair, vessel=vessel), tmp_path / "pairs.h5")


def test_invalid_vessel_rejected_before_publication(tmp_path):
    pair = _pair(tmp_path)
    with pytest.raises(ValueError, match="vessel"):
        export_pairs(_manifest(tmp_path, pair, vessel="both"), tmp_path / "pairs.h5")
    assert not (tmp_path / "pairs.h5").exists()
