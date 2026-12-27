"""Export reviewed B1 and post-squat signals for one vessel class on each subject's B1 grid."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from .schema import arterial_pairs as schema
from .schema.arterial_inputs import BAND_LIMITS_HZ, CHANNEL_METHODS, CHANNEL_UNITS, WALL_MASK
from .schema.doppler_view import DV_ARTERY_MASK_PATH, DV_VEIN_MASK_PATH
from .schema.eyeflow_output import EyeFlowOutputPaths
from .schema.provenance import read_dataset_attrs


def _dataset(group: h5py.Group, name: str, kinds: str = "biuf") -> h5py.Dataset:
    node = group.get(name)
    if not isinstance(node, h5py.Dataset) or node.shape is None or node.dtype.kind not in kinds:
        raise ValueError(f"{group.name}/{name} missing or invalid dataset")
    return node


def _validate_calibration(group: h5py.Group) -> None:
    for name, limits in BAND_LIMITS_HZ.items():
        if not np.array_equal(_dataset(group, name)[()], limits):
            raise ValueError(f"Expected {name} = {limits}")
    for name in schema.SHARED_CALIBRATION:
        value = _dataset(group, name, "iuf")[()]
        if np.shape(value) or not np.isfinite(value) or value <= 0:
            raise ValueError(f"Expected a finite positive {name}")
    rate = group[schema.SPECTRAL_RATE][()]
    if rate / 2 < max(upper for _, upper in BAND_LIMITS_HZ.values()):
        raise ValueError("Spectral sampling rate cannot support the requested bands")
    if _dataset(group, schema.FFT_SIZE, "iu")[()] < 2:
        raise ValueError("Invalid FFT size")


def _validate_timing(group: h5py.Group, samples: int, beats: int) -> None:
    phase = _dataset(group, schema.PHASE, "f")[()]
    if samples != 97 or not np.array_equal(phase, (np.arange(97) / 97).astype(phase.dtype)):
        raise ValueError("Expected the 97 phase samples j/97")
    durations = _dataset(group, schema.DURATIONS, "f")[()]
    if np.shape(durations) != (beats,) or not np.all(np.isfinite(durations) & (durations > 0)):
        raise ValueError("Expected a finite positive beat_duration_s per beat")
    for name in schema.BEAT_FIELDS:
        if name in group and _dataset(group, name).shape != (beats,):
            raise ValueError(f"{name} must have one value per beat")
    start, stop, _ = schema.BEAT_FIELDS
    if start in group or stop in group:
        starts = _dataset(group, start, "iu")[()]
        stops = _dataset(group, stop, "iu")[()]
        dt = _dataset(group, schema.FRAME_INTERVAL, "f")[()]
        if (np.shape(dt) or not np.isfinite(dt) or dt <= 0 or np.any(starts < 0)
                or np.any(stops <= starts) or not np.array_equal(starts[1:], stops[:-1])
                or not np.allclose((stops - starts) * dt, durations, atol=0, rtol=1e-6)):
            raise ValueError("Beat frames disagree with the recorded timing")


@dataclass(frozen=True)
class _Recording:
    """Two verified groups in a single recording, or one legacy arterial group."""

    moments: h5py.Group
    bands: h5py.Group

    def channel(self, name: str) -> h5py.Dataset:
        group = self.moments if CHANNEL_METHODS[name] == "doppler_moments" else self.bands
        legacy = schema.LEGACY_WALL_CHANNELS.get(name)
        if legacy and name not in group and legacy in group:
            return _dataset(group, legacy)
        return _dataset(group, name)


def _check_mask_reference(group: h5py.Group, vessel: schema.Vessel, *, legacy: bool) -> None:
    paths = EyeFlowOutputPaths.active().segmentation
    dv_mask = DV_ARTERY_MASK_PATH if vessel == "artery" else DV_VEIN_MASK_PATH
    ef_mask = paths.artery.mask if vessel == "artery" else paths.vein.mask
    fields = ((schema.WALL_RADIUS, "reference_edge", dv_mask), (WALL_MASK, "source", ef_mask))
    for name, attr, expected in fields:
        if legacy and name not in group:
            continue
        value = read_dataset_attrs(_dataset(group, name)).get(attr)
        if legacy and value is None:
            continue
        if not isinstance(value, str) or value.strip("/") != expected.strip("/"):
            raise ValueError(f"{group.name}/{name} requires {vessel} {attr} = {expected}")


def _recording_groups(source: h5py.File, vessel: schema.Vessel) -> _Recording:
    paths = EyeFlowOutputPaths.active()
    moment_path = paths.vessel_channels_root("doppler_moments", vessel)
    band_path = paths.vessel_channels_root("frequency_bands", vessel)
    if (vessel == "artery" and moment_path not in source and band_path not in source
            and schema.LEGACY_ARTERIAL_ROOT in source):
        group = source[schema.LEGACY_ARTERIAL_ROOT]
        if not isinstance(group, h5py.Group):
            raise ValueError("Invalid legacy arterial group")
        _check_mask_reference(group, vessel, legacy=True)
        return _Recording(group, group)

    moments, bands = source.get(moment_path), source.get(band_path)
    if not isinstance(moments, h5py.Group) or not isinstance(bands, h5py.Group):
        raise ValueError(f"Expected {vessel} channels at both {moment_path} and {band_path}")
    for group in (moments, bands):
        _check_mask_reference(group, vessel, legacy=False)
    for name in schema.SHARED_FIELDS:
        if name not in moments and name not in bands:
            continue
        first, second = _dataset(moments, name), _dataset(bands, name)
        if not np.array_equal(first[()], second[()], equal_nan=True):
            raise ValueError(f"{vessel} moments and band ratios disagree on {name}")
        # Equal samples on different axes or in different units are not aligned.
        for key in ("dimDesc", "unit", "origin", "image_origin", "y_axis_direction"):
            if not np.array_equal(first.attrs.get(key), second.attrs.get(key)):
                raise ValueError(f"{vessel} moments and band ratios disagree on {name}.{key}")
    return _Recording(moments, bands)


def _validate_source(source: h5py.File, vessel: schema.Vessel) -> _Recording:
    if "pipeline_status" in source.attrs:
        raw = source.attrs["pipeline_status"]
        status = json.loads(raw) if isinstance(raw, (str, bytes)) else None
        shared = status.get("shared") if isinstance(status, dict) else None
        if not isinstance(shared, dict) or shared.get("arterial_channels") != "succeeded":
            raise ValueError(f"{source.filename} has no successful arterial_channels status")
    recording = _recording_groups(source, vessel)
    group = recording.moments
    shape = recording.channel("sigma").shape
    if not shape or len(shape) != 4 or min(shape) < 1:
        raise ValueError("Expected nonempty vessel channels with axes (t,b,k,r)")
    for name, unit in CHANNEL_UNITS.items():
        channel = recording.channel(name)
        attrs = read_dataset_attrs(channel)
        if attrs.get("vessel", vessel) != vessel:
            raise ValueError(f"{channel.name} does not contain {vessel} signals")
        axes = np.asarray(attrs.get("dimDesc", ())).astype(str).reshape(-1).tolist()
        units = np.asarray(attrs.get("unit", ())).astype(str).reshape(-1).tolist()
        if channel.shape != shape or channel.dtype.kind != "f":
            raise ValueError(f"{name} must be a floating array of shape {shape}")
        if axes != ["t", "b", "k", "r"] or units != [unit]:
            raise ValueError(f"{name} requires dimDesc (t,b,k,r) and unit {unit}")

    _validate_timing(group, *shape[:2])
    _validate_calibration(group)
    for name, size in zip(schema.GRID_IDS, shape[2:]):
        if not np.array_equal(_dataset(group, name, "iu")[()], np.arange(size)):
            raise ValueError(f"{name} must be native zero-based indices")
    valid = _dataset(group, schema.VALID, "biu")[()]
    if np.shape(valid) != shape[2:] or not np.isin(valid, (0, 1)).all():
        raise ValueError("Expected a binary valid_segments mask with axes (k,r)")
    if schema.BRANCH_LABELS in group:
        if _dataset(group, schema.BRANCH_LABELS).shape != (shape[2],):
            raise ValueError("Expected one native branch label per branch")
    for name in schema.SEGMENT_FIELDS:
        if name not in group:
            continue
        field = _dataset(group, name)
        if field.shape != shape[2:]:
            raise ValueError(f"{name} must use axes (k,r)")
        if name in schema.SEGMENT_QC_UNITS:
            attrs = read_dataset_attrs(field)
            unit = schema.SEGMENT_QC_UNITS[name]
            if (not np.array_equal(attrs.get("dimDesc"), ["k", "r"])
                    or not np.array_equal(attrs.get("unit"), unit)):
                raise ValueError(f"{name} requires dimDesc (k,r) and unit {unit}")
    return recording


def _validate_assignments(group: h5py.Group, indices: np.ndarray) -> None:
    valid = group[schema.VALID][()]
    if len(np.unique(indices, axis=0)) != len(indices):
        raise ValueError("Segment matches must be one-to-one")
    for k, r in indices:
        if not (0 <= k < valid.shape[0] and 0 <= r < valid.shape[1] and valid[k, r]):
            raise ValueError(f"Invalid segment ({k}, {r})")


def _copy_metadata(source: h5py.Group, output: h5py.Group, names: tuple[str, ...]) -> None:
    for name in names:
        if name in source:
            dataset = _dataset(source, name)
            copied = output.create_dataset(name, data=dataset[()])
            copied.attrs.update(read_dataset_attrs(dataset))


def _copy_wall_mask(source: h5py.Group, output: h5py.Group) -> None:
    """Keep the complete recording's bilateral support on its own spatial grid."""
    if WALL_MASK not in source:
        return
    mask = _dataset(source, WALL_MASK, "bu")
    attrs = read_dataset_attrs(mask)
    axes = np.asarray(attrs.get("dimDesc", ())).astype(str).reshape(-1).tolist()
    if (mask.ndim != 2 or not all(mask.shape) or axes != ["x", "y"]
            or attrs.get("image_origin") != "lower_left"):
        raise ValueError(f"{mask.name} requires a nonempty lower-left (x,y) mask")
    if mask.dtype == np.bool_:
        attrs.setdefault("original_class", "bool")
    if mask.dtype not in (np.bool_, np.uint8) or attrs.get("original_class") != "bool":
        raise ValueError(f"{mask.name} must be a Boolean mask")
    values = mask[()]
    if np.any(values > 1):
        raise ValueError(f"{mask.name} must be binary")
    copied = output.create_dataset(WALL_MASK, data=values, compression="gzip")
    copied.attrs.update(attrs)


def _write_condition(
    recording: _Recording,
    output: h5py.Group,
    grid: tuple[int, int],
    target_indices: np.ndarray,
    source_indices: np.ndarray,
) -> None:
    source = recording.moments
    output.attrs["source_filename"] = Path(source.file.filename).name
    _copy_metadata(source, output, schema.METADATA)
    _copy_wall_mask(source, output)
    _copy_metadata(
        source, output.create_group(schema.SOURCE_GRID),
        (*schema.GRID_IDS, schema.VALID, schema.BRANCH_LABELS, *schema.SEGMENT_FIELDS),
    )
    for name in CHANNEL_UNITS:
        channel = recording.channel(name)
        t, b = channel.shape[:2]
        aligned = output.create_dataset(
            name, shape=(t, b, *grid), dtype=channel.dtype, fillvalue=np.nan,
            chunks=(t, min(32, b), 1, 1), compression="gzip", shuffle=True,
        )
        aligned.attrs.update(read_dataset_attrs(channel))
        for (k, r), (src_k, src_r) in zip(target_indices, source_indices):
            aligned[:, :, k, r] = channel[:, :, src_k, src_r]


def _write_pair(
    output: h5py.Group, pair: schema.ReviewedPair, rest_path: Path, post_path: Path,
    vessel: schema.Vessel,
) -> None:
    with h5py.File(rest_path, "r") as rest_file, h5py.File(post_path, "r") as post_file:
        baseline_recording = _validate_source(rest_file, vessel)
        exercise_recording = _validate_source(post_file, vessel)
        rest, post = baseline_recording.moments, exercise_recording.moments
        # Equal spectral sampling rates and FFT lengths imply identical absolute frequency bins.
        for name in (schema.PHASE, *schema.SHARED_CALIBRATION):
            if not np.array_equal(rest[name][()], post[name][()]):
                raise ValueError(f"B1 and post_squat have different {name} values")
        # Earlier exports could measure a two-pixel strip after the watershed
        # had removed the outer row. A matching radius alone is insufficient.
        rest_edge = read_dataset_attrs(rest[schema.WALL_RADIUS]).get("reference_edge")
        post_edge = read_dataset_attrs(post[schema.WALL_RADIUS]).get("reference_edge")
        if rest_edge != post_edge:
            raise ValueError("B1 and post_squat use different vessel mask edges")
        matches = np.asarray(pair.matches, dtype=np.int64)
        baseline = matches[:, :2]
        exercise = matches[:, 2:]
        _validate_assignments(rest, baseline)
        _validate_assignments(post, exercise)

        subject = output.create_group(pair.subject_id)
        subject.attrs["reviewed"] = pair.reviewed
        _copy_metadata(rest, subject, schema.GRID_IDS)
        table = subject.create_dataset(schema.MATCHES, data=matches)
        table.attrs["columns"] = schema.MATCH_COLUMNS
        matched = np.zeros(rest[schema.VALID].shape, dtype=bool)
        matched[tuple(baseline.T)] = True
        subject.create_dataset(schema.MATCHED, data=matched).attrs["dimDesc"] = ["k", "r"]
        conditions = zip(
            schema.CONDITIONS, (baseline_recording, exercise_recording), (baseline, exercise),
            strict=True,
        )
        for condition, source, indices in conditions:
            target = subject.create_group(condition)
            _write_condition(source, target, matched.shape, baseline, indices)


def export_pairs(manifest: Path, destination: Path) -> Path:
    """Publish a new, self-contained HDF5 after validating every reviewed pair."""
    raw = manifest.read_bytes()
    cohort = schema.PairManifest.model_validate_json(raw)
    if destination.exists():
        raise FileExistsError(destination)
    used: set[tuple[int, int] | Path] = set()
    with TemporaryDirectory(dir=destination.parent) as directory:
        staged = Path(directory) / "pairs.h5"
        with h5py.File(staged, "x") as output:
            output.attrs["vessel"] = cohort.vessel
            output.attrs["schema"] = (
                schema.PAIR_SCHEMA if cohort.vessel == "artery" else schema.VENOUS_PAIR_SCHEMA
            )
            output.attrs["manifest_sha256"] = hashlib.sha256(raw).hexdigest()
            subjects = output.create_group(schema.SUBJECTS)
            for pair in cohort.subjects:
                if not pair.reviewed:
                    raise ValueError(f"{pair.subject_id} requires explicit review")
                if pair.subject_id in subjects:
                    raise ValueError(f"Duplicate subject {pair.subject_id}")
                rest = manifest.parent / pair.B1
                post = manifest.parent / pair.post_squat
                for path in (rest, post):
                    info = path.stat()
                    key = (info.st_dev, info.st_ino) if info.st_ino else path.resolve()
                    if key in used:
                        raise ValueError(f"Reused acquisition {path}")
                    used.add(key)
                try:
                    _write_pair(subjects, pair, rest, post, cohort.vessel)
                except ValueError as exc:
                    raise ValueError(f"{pair.subject_id}: {exc}") from exc
        # POSIX rename can overwrite an existing destination. Windows rename fails safely.
        if os.name == "nt":
            staged.rename(destination)
        else:
            os.link(staged, destination)
    return destination


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="Reviewed JSON manifest")
    parser.add_argument("destination", type=Path, help="New paired HDF5 file")
    args = parser.parse_args()
    try:
        export_pairs(args.manifest, args.destination)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
