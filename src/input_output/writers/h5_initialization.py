"""Initialize EyeFlow HDF5 files and copy selected source metadata."""

import json
import re
from contextlib import contextmanager
from pathlib import Path
from typing import TYPE_CHECKING

import h5py
import numpy as np
from input_output.readers.nodes import is_group

from app_settings import UserSettings, app_version
from ..schema.doppler_view import (
    DV_APP_VERSIONS_PATH,
    DV_EYE_LATERALITY_CONFIDENCE_PATH,
    DV_EYE_LATERALITY_PATH,
)
from ..schema.eyeflow_output import EyeFlowOutputPaths
from ..schema.holodoppler import HD_OUTPUT_PASSTHROUGH_PATHS
from .h5 import open_h5, resolve_dataset_target, set_attr_safe
from .h5_storage import _DEFAULT_GZIP_LEVEL, _MIN_COMPRESSION_BYTES

if TYPE_CHECKING:
    from input_output.readers.h5 import PipelineInputSource
    from pipeline_engine.output.output_model import OutputModel


def initialize_acquisition_metadata(model: "OutputModel", hd: "PipelineInputSource") -> None:
    """Write shared camera and timing metadata."""
    from .h5_output import PipelineH5Output

    if hd.h5.h5file is None:
        return
    schema = EyeFlowOutputPaths.active()
    source = hd.as_holodoppler()
    values = {}
    try:
        pitch = source.pixel_pitch()
    except (KeyError, TypeError, ValueError):
        pass
    else:
        values[schema.pixel_pitch_camera_m] = (
            np.asarray(pitch.xy_m),
            {
                "unit": "m", "source": pitch.source, "axis_order": ["x", "y"],
                "source_axis_order": pitch.hd_axis_order or "yx",
                "source_axis_order_assumed": pitch.hd_axis_order is None,
            },
        )
    try:
        frequency = source.sampling_frequency_hz()
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        pass
    else:
        values[schema.sampling_frequency_hz] = (frequency, {"unit": "Hz"})
    try:
        timing = source.timing()
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        pass
    else:
        values[f"{schema.meta_root}/BatchStride/value"] = np.float32(timing.batch_stride)
        values[f"{schema.meta_root}/FrameIntervalSeconds/value"] = (np.float32(timing.dt_seconds), {"unit": "s"})
    with model.checkpoint(owner="runtime"):
        PipelineH5Output(model).write_many(values)


def initialize_output_h5(
    h5file: h5py.File,
    *,
    holodoppler_source_file: str | None = None,
    dopplerview_source_file: str | None = None,
    holodoppler_source_h5: h5py.File | None = None,
    dopplerview_source_h5: h5py.File | None = None,
) -> None:
    set_attr_safe(h5file, "eyeflow_version", _project_version())
    if holodoppler_source_file:
        h5file.attrs["holodoppler_source_file"] = holodoppler_source_file

        # Pass registration and zernike data through to their output schema paths.
        if UserSettings.current().copy_hd_passthrough:
            with _source_handle(holodoppler_source_h5, holodoppler_source_file) as source_h5:
                for source_path, output_path in HD_OUTPUT_PASSTHROUGH_PATHS:
                    if source_h5.get(source_path) is None:
                        continue
                    output_group, output_name = resolve_dataset_target(
                        h5file,
                        output_path,
                    )
                    if output_name in output_group:
                        del output_group[output_name]
                    _copy_source_object(source_h5[source_path], output_group, output_name)
    if dopplerview_source_file:
        h5file.attrs["dopplerview_source_file"] = dopplerview_source_file
    _initialize_app_versions(h5file, dopplerview_source_file, dopplerview_source_h5)
    primary_source = holodoppler_source_file or dopplerview_source_file
    if primary_source:
        h5file.attrs["source_file"] = primary_source


def _initialize_app_versions(
    h5file: h5py.File,
    dopplerview_source_file: str | None,
    dopplerview_source_h5: h5py.File | None = None,
) -> None:
    """Write application versions as one scalar JSON dataset."""

    versions: dict[str, object] = {}
    if dopplerview_source_file:
        with _source_handle(dopplerview_source_h5, dopplerview_source_file) as source_h5:
            source_versions = source_h5.get(DV_APP_VERSIONS_PATH)
            versions = _read_app_versions(source_versions)
            _copy_dopplerview_laterality(h5file, source_h5)

    versions["EF_version"] = _project_version()
    group, name = resolve_dataset_target(h5file, EyeFlowOutputPaths.active().app_versions)
    if name in group:
        del group[name]
    group.create_dataset(
        name,
        data=json.dumps(versions),
        dtype=h5py.string_dtype(encoding="utf-8"),
    )


def _copy_dopplerview_laterality(h5file: h5py.File, source_h5: h5py.File) -> None:
    segmentation = EyeFlowOutputPaths.active().segmentation
    paths = (
        (DV_EYE_LATERALITY_PATH, segmentation.laterality.eye_laterality),
        (
            DV_EYE_LATERALITY_CONFIDENCE_PATH,
            segmentation.laterality.eye_laterality_confidence,
        ),
    )
    for source_path, output_path in paths:
        source = source_h5.get(source_path)
        if source is None:
            continue
        output_group, output_name = resolve_dataset_target(h5file, output_path)
        if output_name in output_group:
            del output_group[output_name]
        _copy_source_object(source, output_group, output_name)


@contextmanager
def _source_handle(existing: h5py.File | None, path: str):
    if existing is not None:
        yield existing
    else:
        with open_h5(path, "r") as source_h5:
            yield source_h5


def _copy_source_object(source, parent: h5py.Group, name: str) -> None:
    """Copy external metadata with lossless compression where HDF5 permits it."""
    if hasattr(parent, "store_dataset"):
        if is_group(source):
            target = parent.create_group(name)
            for child_name, child in source.items():
                _copy_source_object(child, target, child_name)
        else:
            storage = parent.file.storage
            value = (storage.store_array(source) if source.dtype.kind in "biufc"
                     and source.size * source.dtype.itemsize >= 65536 else source[()])
            compressible = (
                source.ndim and source.dtype.kind in "biufc"
                and source.size * source.dtype.itemsize >= _MIN_COMPRESSION_BYTES
            )
            options = (
                {"compression": "gzip", "compression_opts": _DEFAULT_GZIP_LEVEL, "shuffle": True}
                if compressible else {}
            )
            target = parent.store_dataset(name, value, options)
        for key, value in source.attrs.items():
            target.attrs[key] = value
        return
    if isinstance(source, h5py.Group):
        # Retain link semantics for exports that use aliases or external links.
        links = [source.get(key, getlink=True) for key in source.keys()]
        if any(not isinstance(link, h5py.HardLink) for link in links):
            source.file.copy(source, parent, name=name)
            return
        target = parent.create_group(name)
        for key, value in source.attrs.items():
            target.attrs[key] = value
        for child_name, child in source.items():
            _copy_source_object(child, target, child_name)
        return
    if not isinstance(source, h5py.Dataset):
        source.file.copy(source, parent, name=name)
        return
    if (
        source.ndim == 0 or source.dtype.kind not in "biufc"
        or source.size * source.dtype.itemsize < _MIN_COMPRESSION_BYTES
        or source.is_virtual
        or any(
            h5py.check_dtype(ref=source.attrs.get_id(key).dtype) is not None
            for key in source.attrs
        )
    ):
        source.file.copy(source, parent, name=name)
        return
    target = parent.create_dataset(
        name,
        shape=source.shape,
        dtype=source.dtype,
        maxshape=source.maxshape,
        chunks=source.chunks or True,
        compression="gzip",
        compression_opts=_DEFAULT_GZIP_LEVEL,
        shuffle=True,
        fillvalue=source.fillvalue,
    )
    for selection in target.iter_chunks():
        target[selection] = source[selection]
    for key, value in source.attrs.items():
        target.attrs[key] = value


def _read_app_versions(source_versions) -> dict[str, object]:
    if isinstance(source_versions, h5py.Dataset):
        value = _scalar_text(source_versions[()])
        if value is None:
            return {}
        try:
            parsed = json.loads(value)
        except json.JSONDecodeError:
            return {}
        return parsed if isinstance(parsed, dict) else {}

    # Accept the group representation emitted by older EyeFlow builds.
    if isinstance(source_versions, h5py.Group):
        versions: dict[str, object] = {}
        for key, value in source_versions.items():
            if isinstance(value, h5py.Dataset):
                scalar = _scalar_text(value[()])
                if scalar is not None:
                    versions[str(key)] = scalar
        return versions
    return {}


def _scalar_text(value) -> str | None:
    if isinstance(value, np.ndarray):
        if value.size != 1:
            return None
        value = value.reshape(-1)[0]
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value) if value is not None else None


def _project_version() -> str:
    pyproject_path = Path(__file__).resolve().parents[3] / "pyproject.toml"
    try:
        pyproject_text = pyproject_path.read_text(encoding="utf-8")
    except OSError:
        pyproject_text = ""

    match = re.search(r'(?m)^version\s*=\s*"([^"]+)"\s*$', pyproject_text)
    return match.group(1) if match else (app_version() or "unknown")


