"""Path layout for a HOLO marker or a directly selected companion-data folder."""

from dataclasses import dataclass
from pathlib import Path
from collections.abc import Collection

import h5py
import os

from ..schema import DOPPLER_VIEW_LAYOUT, HOLODOPPLER_LAYOUT, SourceFileLayout

HDF5_SUFFIXES = (".h5", ".hdf5")
INPUT_LAYOUTS = (HOLODOPPLER_LAYOUT, DOPPLER_VIEW_LAYOUT)


@dataclass(frozen=True)
class HoloRunInputs:
    """Companion paths checked together for a single acquisition."""

    layout: "HoloRunLayout"
    hd_h5: Path | None = None
    dv_h5: Path | None = None
    errors: tuple[str, ...] = ()

    @property
    def ready(self) -> bool:
        return self.hd_h5 is not None and self.dv_h5 is not None and not self.errors

    def require(self) -> tuple[Path, Path]:
        if self.hd_h5 is None or self.dv_h5 is None or self.errors:
            raise FileNotFoundError(
                "Missing required input data for the selected run:\n\n" + "\n\n".join(self.errors)
            )
        return self.hd_h5, self.dv_h5


@dataclass(frozen=True)
class HoloRunLayout:
    _holo_path: Path
    _stem: str
    _root_dir: Path
    _input_path: Path | None = None

    @classmethod
    def from_holo(
        cls,
        holo_path: str | Path,
        *,
        output_root: str | Path | None = None,
    ) -> "HoloRunLayout":
        path = _absolute(Path(holo_path).expanduser())
        root = _absolute(Path(output_root).expanduser()) if output_root else path.parent
        stem = path.stem
        run_dir = root / stem
        if (
            output_root is None
            and os.path.normcase(root.name) == os.path.normcase(stem)
            and _has_companion_folder(root, stem)
            and not _has_companion_folder(run_dir, stem)
        ):
            run_dir = root
        return cls(_holo_path=path, _stem=stem, _root_dir=run_dir)

    @classmethod
    def from_run_directory(cls, directory: str | Path) -> "HoloRunLayout":
        root = Path(directory).expanduser().resolve()
        return cls(
            _holo_path=root.parent / f"{root.name}.holo",
            _stem=root.name,
            _root_dir=root,
            _input_path=root,
        )

    @property
    def input_path(self) -> Path:
        """Actual selected source; holo_path remains the canonical naming anchor."""
        return self._input_path if self._input_path is not None else self._holo_path

    @property
    def holo_path(self) -> Path:
        return self._holo_path

    @property
    def stem(self) -> str:
        return self._stem

    @property
    def root_dir(self) -> Path:
        return self._root_dir

    @property
    def ef_dir(self) -> Path:
        return self._run_dir("EF")

    @property
    def hd_h5(self) -> Path:
        return self._input_h5(HOLODOPPLER_LAYOUT)

    @property
    def dv_h5(self) -> Path:
        return self._input_h5(DOPPLER_VIEW_LAYOUT)

    @property
    def has_hd_h5(self) -> bool:
        return self._has_h5(HOLODOPPLER_LAYOUT)

    @property
    def has_dv_h5(self) -> bool:
        return self._has_h5(DOPPLER_VIEW_LAYOUT)

    def require_inputs(self) -> None:
        self.inspect_inputs().require()

    def inspect_inputs(self, child_folders: Collection[str] | None = None) -> HoloRunInputs:
        """Inspect the acquisition directory once and resolve both companions."""
        if child_folders is None:
            try:
                with os.scandir(self.root_dir) as entries:
                    expected = {os.path.normcase(self._input_dir(schema).name) for schema in INPUT_LAYOUTS}
                    child_folders = {
                        entry.name for entry in entries
                        if os.path.normcase(entry.name) in expected and entry.is_dir()
                    }
            except (FileNotFoundError, NotADirectoryError):
                return HoloRunInputs(self, errors=(f"Could not find data folder:\n{self.root_dir}",))
            except OSError as exc:
                return HoloRunInputs(self, errors=(str(exc),))
        folders = {os.path.normcase(name) for name in child_folders}
        errors: list[str] = []
        paths = []
        for schema in INPUT_LAYOUTS:
            try:
                if os.path.normcase(self._input_dir(schema).name) not in folders:
                    raise self._missing_h5(schema)
                paths.append(self._input_h5(schema))
            except OSError as exc:
                paths.append(None)
                errors.append(str(exc))
        return HoloRunInputs(self, *paths, errors=tuple(errors))

    def _run_dir(self, suffix: str) -> Path:
        return self._root_dir / f"{self._stem}_{suffix}"

    def _input_dir(self, schema: SourceFileLayout) -> Path:
        return self._run_dir(schema.companion_suffix)

    def _h5_dir(self, schema: SourceFileLayout) -> Path:
        return self._input_dir(schema) / schema.h5_folder_name

    def _preferred_h5(self, schema: SourceFileLayout) -> Path:
        folder_name = f"{self._stem}_{schema.companion_suffix}"
        filename = schema.h5_filename_template.format(
            stem=self._stem,
            folder=folder_name,
            companion=schema.companion_suffix,
        )
        return self._h5_dir(schema) / filename

    def _input_h5(self, schema: SourceFileLayout) -> Path:
        preferred = self._preferred_h5(schema)
        if preferred.is_file() and h5py.is_hdf5(preferred):
            return preferred
        files = self._h5_files(schema, preferred)
        if not files:
            raise self._missing_h5(schema)
        if len(files) == 1:
            return files[0]
        candidates = "\n".join(str(path) for path in files)
        raise FileNotFoundError(
            f"Multiple {schema.label} HDF5 files found in:\n{self._h5_dir(schema)}\n\n"
            f"Expected one file, preferably named:\n{preferred.name}\n\n"
            f"Candidates:\n{candidates}"
        )

    def _missing_h5(self, schema: SourceFileLayout) -> FileNotFoundError:
        return FileNotFoundError(
            f"{schema.label} HDF5 file missing in expected folder:\n{self._h5_dir(schema)}"
        )

    def _has_h5(self, schema: SourceFileLayout) -> bool:
        try:
            self._input_h5(schema)
        except FileNotFoundError:
            return False
        return True

    def _h5_files(self, schema: SourceFileLayout, preferred: Path) -> list[Path]:
        folder = self._h5_dir(schema)
        try:
            with os.scandir(folder) as entries:
                return sorted(Path(entry.path) for entry in entries
                              if Path(entry.name).suffix.lower() in HDF5_SUFFIXES
                              and os.path.normcase(entry.name) != os.path.normcase(preferred.name)
                              and entry.is_file() and h5py.is_hdf5(entry.path))
        except (FileNotFoundError, NotADirectoryError):
            return []


def _has_companion_folder(run_dir: Path, stem: str) -> bool:
    return any((run_dir / f"{stem}_{schema.companion_suffix}").is_dir() for schema in INPUT_LAYOUTS)


def _absolute(path: Path) -> Path:
    return path if path.is_absolute() else Path.cwd() / path
