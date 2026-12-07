"""Discover HOLO markers and matching HD/DV run folders without opening HDF5."""

from __future__ import annotations

import os
from collections.abc import Callable, Iterator
from pathlib import Path

from .layout import INPUT_LAYOUTS, HoloRunLayout


def is_run_directory(directory: Path) -> bool:
    """Require matching HD and DV directories; existing EF/AE output is optional."""
    directory = directory.expanduser().resolve()
    return directory.is_dir() and all(
        (directory / f"{directory.name}_{layout.companion_suffix}").is_dir()
        for layout in INPUT_LAYOUTS
    )


def run_input_key(path: Path) -> str:
    """Deduplicate a marker and its companion-data directory as one run."""
    identity = path
    if path.suffix.lower() == ".holo" and not path.is_dir():
        identity = HoloRunLayout.from_holo(path).root_dir
    return os.path.normcase(str(identity.resolve()))


def discover_run_inputs(directory: Path) -> list[Path]:
    """Search the selected directory itself and its descendants for input runs.

    Keep existing markers when available. Otherwise return the real run folder;
    the canonical sibling .holo path is used only as an internal naming anchor.
    Validation of HDF5 files belongs to normal run-spec resolution.
    """
    return sorted((path for path, _ in iter_run_inputs(directory)), key=lambda path: str(path).casefold())


def iter_run_inputs(
    directory: Path, *, should_stop: Callable[[], bool] | None = None,
    on_error: Callable[[OSError], None] | None = None,
) -> Iterator[tuple[Path, tuple[str, ...] | None]]:
    """Yield run paths and their already enumerated acquisition subfolders."""
    directory = directory.expanduser().resolve()
    if not directory.is_dir():
        raise NotADirectoryError(f"Input folder does not exist: {directory}")
    markers: dict[str, Path] = {}

    def fail_scan(error: OSError) -> None:
        raise error

    for root_name, folders, filenames in os.walk(directory, onerror=on_error or fail_scan):
        if should_stop is not None and should_stop():
            return
        root = Path(root_name)
        marker = markers.pop(os.path.normcase(root_name), None)
        children = {os.path.normcase(name): name for name in folders}
        required = {os.path.normcase(f"{root.name}_{layout.companion_suffix}") for layout in INPUT_LAYOUTS}
        if root == directory and required.issubset(children):
            sibling = root.parent / f"{root.name}.holo"
            marker = sibling if sibling.is_file() else None
        if marker is not None or required.issubset(children):
            yield marker or root, tuple(folders)
            owned = required | {os.path.normcase(f"{root.name}_{suffix}") for suffix in ("EF", "AE")}
            folders[:] = [name for name in folders if os.path.normcase(name) not in owned]
        folders.sort(key=str.casefold)
        descend = {os.path.normcase(name) for name in folders}
        for name in sorted(filenames, key=str.casefold):
            if Path(name).suffix.lower() != ".holo":
                continue
            path = root / name
            if not path.is_file():
                continue
            child = os.path.normcase(path.stem)
            if child in descend and not (root / children[child]).is_symlink():
                key = os.path.normcase(str(root / children[child]))
                markers.setdefault(key, path)
            else:
                yield path, None
