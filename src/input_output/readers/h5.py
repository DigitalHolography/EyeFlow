"""Raw HD/DV HDF5 access and companion sidecar reading."""

from __future__ import annotations

import json
from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
from typing import TYPE_CHECKING, Any

import h5py
from input_output.readers.nodes import is_dataset
import numpy as np

from ..schema.base import SourceFileLayout, normalize_h5_path
from ..schema.doppler_view import DOPPLER_VIEW_LAYOUT
from ..schema.holodoppler import HOLODOPPLER_LAYOUT

if TYPE_CHECKING:
    from ..schema.doppler_view import DopplerViewSource
    from ..schema.holodoppler import HolodopplerSource

_MISSING = object()


class MergedAttrs(Mapping[str, object]):
    """Read source attributes in precedence order without copying them."""

    def __init__(self, *sources: h5py.File | Mapping[str, object] | None) -> None:
        self._sources = [
            source.attrs if hasattr(source, "attrs") else source
            for source in sources
            if source is not None
        ]

    def __getitem__(self, key: str) -> object:
        sentinel = object()
        value = self.get(key, sentinel)
        if value is sentinel:
            raise KeyError(key)
        return value

    def __iter__(self) -> Iterator[str]:
        seen: set[str] = set()
        for source in self._sources:
            for key in source.keys():
                if key not in seen:
                    seen.add(key)
                    yield str(key)

    def __len__(self) -> int:
        return sum(1 for _ in self)

    def get(self, key: str, default=None):
        for source in self._sources:
            if key in source:
                return source[key]
        return default


class RawH5SourceReader:
    """Explicit-path reader for one locked HDF5 source."""

    def __init__(self, *, h5file: h5py.File | None, label: str) -> None:
        self.h5file = h5file
        self.label = label
        self._array_cache = {}

    @property
    def filename(self) -> str | None:
        if self.h5file is None:
            return None
        return self.h5file.filename

    @property
    def available(self) -> bool:
        return self.h5file is not None

    def require(self) -> None:
        if self.h5file is None:
            raise ValueError(f"{self.label} HDF5 input is required.")

    def keys(self):
        if self.h5file is None:
            return ()
        return self.h5file.keys()

    def get(self, path: str, default=None):
        if self.h5file is None:
            return default
        found = self.h5file.get(normalize_h5_path(path))
        return default if found is None else found

    def __getitem__(self, path: str):
        found = self.get(path)
        if found is None:
            raise KeyError(path)
        return found

    def __contains__(self, path: object) -> bool:
        return isinstance(path, str) and self.get(path) is not None

    def dataset(self, paths: str | tuple[str, ...], *, required: bool = True,
                ndim: int | None = None, kinds: str | None = None,
                ignore_groups: bool = False):
        """Resolve aliases lazily; absent inputs return None unless required."""
        paths = (paths,) if isinstance(paths, str) else paths
        for path in paths:
            node = self.get(path)
            if node is None or (ignore_groups and not is_dataset(node)):
                continue
            if not is_dataset(node):
                raise KeyError(f"Missing {self.label} dataset at path '{path}'.")
            dataset = node
            if ndim is not None and dataset.ndim != ndim:
                raise ValueError(
                    f"{self.label} /{path} must be a {ndim}-D dataset, "
                    f"got shape {dataset.shape}."
                )
            if kinds is not None and dataset.dtype.kind not in kinds:
                quantity = "real numeric" if kinds == "iuf" else "numeric"
                raise TypeError(
                    f"{self.label} /{path} must contain {quantity} values, "
                    f"got dtype {dataset.dtype}."
                )
            return dataset
        if required:
            raise KeyError(f"Missing {self.label} dataset. Tried: {', '.join(paths)}")
        return None

    def value(self, path: str, default: Any = _MISSING):
        try:
            return self.dataset(path)[()]
        except KeyError:
            if default is not _MISSING:
                return default
            raise

    def array(
        self,
        path: str,
        *,
        dtype=None,
        flatten: bool = False,
        default: Any = _MISSING,
        cache: bool = False,
    ) -> Any:
        try:
            if cache:
                path = normalize_h5_path(path)
                if path not in self._array_cache:
                    self._array_cache[path] = _read_dataset_array(self.dataset(path))
                # Cache native samples once; every caller owns its conversion
                # and edits, including when another workflow requests a dtype.
                array = np.array(self._array_cache[path], dtype=dtype, copy=True)
            else:
                array = _read_dataset_array(self.dataset(path), dtype=dtype)
        except KeyError:
            if default is _MISSING:
                raise
            if default is None:
                return None
            return np.asarray(default, dtype=dtype)
        return np.ravel(array) if flatten else array


def _read_dataset_array(dataset: h5py.Dataset, *, dtype=None) -> np.ndarray:
    """Read numeric data in the requested dtype without a second full-size copy."""
    if dtype is None:
        return dataset[()]

    requested = np.dtype(dtype)
    if requested == np.dtype(bool):
        return np.asarray(dataset[()], dtype=requested)
    if requested == dataset.dtype:
        return dataset[()]
    if requested.kind in "iufc" and dataset.dtype.kind in "iufc":
        return dataset.astype(requested)[()]
    return np.asarray(dataset[()], dtype=requested)


@dataclass(frozen=True)
class PipelineInputSource:
    """One input HDF5 reader and its parsed sidecar configuration."""

    h5: RawH5SourceReader
    config: dict[str, object]

    @property
    def filename(self) -> str | None:
        return self.h5.filename

    @property
    def available(self) -> bool:
        return self.h5.available

    def require(self) -> None:
        self.h5.require()

    def keys(self):
        return self.h5.keys()

    def get(self, path: str, default=None):
        return self.h5.get(path, default)

    def dataset(self, path: str) -> h5py.Dataset:
        return self.h5.dataset(path)

    def value(self, path: str, default: Any = _MISSING):
        return self.h5.value(path, default)

    def array(
        self,
        path: str,
        *,
        dtype=None,
        flatten: bool = False,
        default: Any = _MISSING,
    ) -> Any:
        return self.h5.array(path, dtype=dtype, flatten=flatten, default=default)

    def as_holodoppler(self) -> HolodopplerSource:
        return self._holodoppler

    def as_dopplerview(self) -> DopplerViewSource:
        return self._dopplerview

    @cached_property
    def _holodoppler(self) -> HolodopplerSource:
        from ..schema import HolodopplerSource

        return HolodopplerSource(self.h5, self.config, cache_parameters=True)

    @cached_property
    def _dopplerview(self) -> DopplerViewSource:
        from ..schema import DopplerViewSource

        return DopplerViewSource(self.h5, self.config, cache_small_arrays=True)


def validate_arterial_export(path: Path, *, bandratio_only: bool) -> None:
    """Check HD metadata and dataset headers before replacing previous EF output."""
    try:
        with h5py.File(path, "r") as hd:
            source = PipelineInputSource(
                RawH5SourceReader(h5file=hd, label="HD"),
                load_h5_sidecar_config(hd, source="hd"),
            )
            adapter = source.as_holodoppler()
            powers = adapter.arterial_powers()
            if bandratio_only:
                # The upstream velocity dependency may support fewer naming
                # conventions than the exact study-window reader.
                try:
                    low, high = adapter.frequency_bands()
                    if low.shape != powers.moment0.shape or high.shape != powers.moment0.shape:
                        raise ValueError("Velocity bands must align with the primary moments.")
                except (KeyError, TypeError, ValueError) as error:
                    raise ValueError(
                        "Band-ratio velocity inputs unavailable. Select doppler_moments "
                        f"for arterial timing. {error}"
                    ) from error
    except (OSError, KeyError, TypeError, ValueError) as error:
        raise ValueError(f"Invalid arterial channel input {path}: {error}") from error


def sidecar_dir_for_h5(h5_path: str | Path, folder_name: str) -> Path:
    """Return a sibling sidecar folder next to an exported HDF5 folder."""
    return Path(h5_path).parent.parent / folder_name


def load_h5_sidecar_config(
    h5file: h5py.File | None, *, source: str | SourceFileLayout
) -> dict[str, object]:
    """Load a source's JSON sidecar while retaining legacy filename fallbacks."""
    if isinstance(source, SourceFileLayout):
        layout = source
    elif source == "hd":
        layout = HOLODOPPLER_LAYOUT
    elif source == "dv":
        layout = DOPPLER_VIEW_LAYOUT
    else:
        raise ValueError(f"Unknown sidecar config source: {source}")
    if h5file is None or h5file.filename is None:
        return {}
    if not layout.config_dir_name or not layout.config_filename:
        return {}
    config_path = _sidecar_config_path(Path(h5file.filename), layout)
    if config_path is None:
        return {}
    try:
        payload = json.loads(config_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    return _normalize_config_keys(payload)


def _sidecar_config_path(h5_path: Path, source: SourceFileLayout) -> Path | None:
    folders = [source.config_dir_name]
    for fallback in ("json", "config"):
        if fallback not in folders:
            folders.append(fallback)
    for folder_name in folders:
        config_dir = sidecar_dir_for_h5(h5_path, folder_name)
        if not config_dir.is_dir():
            continue
        for name in (
            source.config_filename,
            "parameters_holodoppler.json",
            "parameters_holodoppler",
        ):
            candidate = config_dir / name
            if candidate.is_file():
                return candidate
        json_files = sorted(config_dir.glob("*.json"))
        if json_files:
            return json_files[0]
    return None


def _normalize_config_keys(value):
    if isinstance(value, dict):
        return {
            str(key).replace(" ", ""): _normalize_config_keys(val)
            for key, val in value.items()
        }
    if isinstance(value, list):
        return [_normalize_config_keys(item) for item in value]
    return value
