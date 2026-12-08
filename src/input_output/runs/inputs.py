"""Resolve and expand selected HOLO markers, run folders, lists, and ZIP inputs."""

import os
import stat
from collections.abc import Callable, Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

from .layout import HoloRunInputs, HoloRunLayout
from .discovery import discover_run_inputs, is_run_directory, iter_run_inputs
from ..archives import extracted_zip_tree

HOLO_SUFFIX = ".holo"
INPUT_LIST_SUFFIX = ".txt"


@dataclass(frozen=True)
class HoloInputStatus:
    hd: bool
    dv: bool


@dataclass(frozen=True)
class HoloInputList:
    path_stem_pairs: tuple[tuple[Path, str], ...]


@dataclass(frozen=True)
class ExpandedRunInputs:
    """Input paths produced from one CLI source selection."""

    paths: tuple[Path, ...]
    batch_root: Path | None = None


@contextmanager
def expand_run_inputs(data_path: Path) -> Iterator[ExpandedRunInputs]:
    """Expand a CLI file, recursive folder, or ZIP source safely."""

    source = data_path.expanduser().resolve()
    if source.is_file() and source.suffix.lower() == ".zip":
        with extracted_zip_tree(source) as extracted_root:
            paths = _find_holo_inputs(extracted_root)
            if not paths:
                raise ValueError(f"No {HOLO_SUFFIX} files or HD/DV run folders found in {source}")
            batch_root = extracted_root.parent if is_run_directory(extracted_root) else extracted_root
            yield ExpandedRunInputs(tuple(paths), batch_root)
        return

    paths = _find_holo_inputs(source)
    if not paths:
        raise ValueError(f"No {HOLO_SUFFIX} files or HD/DV run folders found under {source}")
    batch_root = (source.parent if is_run_directory(source) else source) if source.is_dir() else None
    yield ExpandedRunInputs(tuple(paths), batch_root)


def _find_holo_inputs(path: Path) -> list[Path]:
    if path.is_file():
        if path.suffix.lower() in {HOLO_SUFFIX, INPUT_LIST_SUFFIX}:
            return [path]
        raise ValueError(
            f"File is not a {HOLO_SUFFIX} or {INPUT_LIST_SUFFIX} file: {path}"
        )
    if path.is_dir():
        return discover_run_inputs(path)
    raise FileNotFoundError(f"Input path does not exist: {path}")


def batch_root(paths: Sequence[Path]) -> Path:
    if not paths:
        return Path.cwd()
    if len(paths) == 1:
        return paths[0].parent
    try:
        return Path(os.path.commonpath([str(path.parent) for path in paths]))
    except ValueError:
        return Path.cwd()


def resolve_holo_run_layout(
    holo_path: Path,
) -> HoloRunLayout:
    holo_path = _absolute(holo_path)
    _validate_holo_file(holo_path)
    run_layout = HoloRunLayout.from_holo(holo_path)
    run_layout.require_inputs()
    return run_layout


def resolve_stem_run_layout(stem: str, root_dir: Path) -> HoloRunLayout:
    run_layout = _stem_layout(stem, _absolute(root_dir))
    run_layout.require_inputs()
    return run_layout


def resolve_selected_run_layouts(
    input_paths: Sequence[Path],
) -> list[HoloRunLayout]:
    return [result.layout for result in resolve_selected_run_inputs(input_paths)]


def resolve_selected_run_inputs(input_paths: Sequence[Path]) -> tuple[HoloRunInputs, ...]:
    return require_run_inputs(iter_input_probes(input_paths))


def require_run_inputs(probes: Iterator[HoloRunInputs] | Sequence[HoloRunInputs]) -> tuple[HoloRunInputs, ...]:
    results = tuple(probes)
    errors = [f"{result.layout.input_path}:\n" + "\n".join(result.errors)
              for result in results if not result.ready]
    if errors:
        raise FileNotFoundError(
            "Missing required input data for one or more selected runs:\n\n" + "\n\n".join(errors)
        )
    if not results:
        raise ValueError("No .holo files or matching HD/DV run folders were found.")
    return results


def iter_input_probes(
    input_paths: Sequence[Path], *, recurse: bool = False, seen: set[str] | None = None,
    should_stop: Callable[[], bool] | None = None,
    on_error: Callable[[Exception], None] | None = None,
) -> Iterator[HoloRunInputs]:
    """Expand a selection and yield each acquisition as its companions are checked."""
    normalized = [_absolute(path) for path in input_paths]
    if not normalized:
        raise ValueError(
            f"Select {HOLO_SUFFIX} files, matching HD/DV run folders, "
            f"or one {INPUT_LIST_SUFFIX} list."
        )
    lists = [path for path in normalized if path.suffix.lower() == INPUT_LIST_SUFFIX and not path.is_dir()]
    if lists and len(normalized) != 1:
        raise ValueError(
            f"Select either one {INPUT_LIST_SUFFIX} list or "
            f"{HOLO_SUFFIX} files and HD/DV run folders."
        )
    candidates = (
        ((_stem_layout(stem, root_dir), None, False)
         for root_dir, stem in _iter_list_entries(lists[0], on_error=on_error))
        if lists else _iter_selected_layouts(normalized, recurse, should_stop, on_error)
    )
    for layout, child_folders, check_marker in candidates:
        if should_stop is not None and should_stop():
            return
        try:
            if seen is not None:
                path_key = os.path.normcase(str(layout.root_dir))
                if path_key in seen:
                    continue
                key = os.path.normcase(str(layout.root_dir.resolve()))
                if key in seen:
                    continue
                seen.update((path_key, key))
            if check_marker:
                _validate_holo_file(layout.holo_path)
            result = layout.inspect_inputs(child_folders)
        except (OSError, ValueError, RuntimeError) as exc:
            result = HoloRunInputs(layout, errors=(str(exc),))
        yield result


def _iter_selected_layouts(paths, recurse, should_stop, on_error):
    for path in paths:
        if should_stop is not None and should_stop():
            return
        try:
            if not path.is_dir():
                yield HoloRunLayout.from_holo(path), None, True
            elif recurse:
                found = False
                for candidate, children in iter_run_inputs(path, should_stop=should_stop, on_error=on_error):
                    layout = (HoloRunLayout.from_holo(candidate) if candidate.suffix.lower() == HOLO_SUFFIX
                              and not candidate.is_dir() else HoloRunLayout.from_run_directory(candidate))
                    # Folder scans count acquisitions. A loose marker can be checked explicitly.
                    if children is None and not layout.root_dir.is_dir():
                        continue
                    found = True
                    yield layout, children, False
                if not found and on_error is not None and (should_stop is None or not should_stop()):
                    on_error(ValueError(f"No acquisition folders were found in {path}."))
            else:
                yield HoloRunLayout.from_run_directory(path), None, False
        except (OSError, ValueError, RuntimeError) as exc:
            if on_error is None:
                raise
            on_error(exc)


def read_holo_input_list(input_list_path: Path) -> HoloInputList:
    return HoloInputList(path_stem_pairs=tuple(_iter_list_entries(input_list_path)))


def _iter_list_entries(
    input_list_path: Path, *, on_error: Callable[[Exception], None] | None = None,
) -> Iterator[tuple[Path, str]]:
    input_list_path = _absolute(input_list_path)
    found = False
    with input_list_path.open(encoding="utf-8-sig") as source:
        for line_number, line in enumerate(source, 1):
            entry = line.strip()
            if entry[:1] in {"\"", "'"} and entry[-1:] == entry[:1]:
                entry = entry[1:-1]
            if entry:
                found = True
                try:
                    parsed = _parse_input_list_entry(entry, input_list_path.parent)
                except (ValueError, RuntimeError) as exc:
                    if on_error is None:
                        raise
                    on_error(ValueError(f"{input_list_path}, line {line_number}: {exc}"))
                else:
                    yield parsed
    if not found:
        raise ValueError(f"Input list is empty:\n{input_list_path}")


def holo_input_status(
    holo_path: Path,
) -> HoloInputStatus:
    path = _absolute(holo_path)
    if path.is_dir():
        layout = HoloRunLayout.from_run_directory(path)
    else:
        try:
            _validate_holo_file(path)
        except (FileNotFoundError, ValueError):
            return HoloInputStatus(hd=False, dv=False)
        layout = HoloRunLayout.from_holo(path)
    return _input_status(layout.inspect_inputs())


def stem_input_status(stem: str, root_dir: Path) -> HoloInputStatus:
    return _input_status(_stem_layout(stem, _absolute(root_dir)).inspect_inputs())


def _input_status(inputs: HoloRunInputs) -> HoloInputStatus:
    return HoloInputStatus(hd=inputs.hd_h5 is not None, dv=inputs.dv_h5 is not None)


def _stem_layout(stem: str, root_dir: Path) -> HoloRunLayout:
    holo_path = root_dir / f"{stem}{HOLO_SUFFIX}"
    if Path(stem).name == stem:
        return HoloRunLayout.from_holo(holo_path)
    return HoloRunLayout(
        _holo_path=holo_path,
        _stem=stem,
        _root_dir=root_dir / stem,
    )


def _parse_input_list_entry(entry: str, default_root_dir: Path) -> tuple[Path, str]:
    path = Path(entry).expanduser()
    if path.suffix.lower() == HOLO_SUFFIX:
        holo_path = _absolute(default_root_dir / path)
        return holo_path.parent, holo_path.stem
    return default_root_dir, entry


def _absolute(path: str | Path) -> Path:
    resolved = Path(path).expanduser()
    return resolved if resolved.is_absolute() else Path.cwd() / resolved


def _validate_holo_file(holo_path: Path) -> None:
    if holo_path.suffix.lower() != HOLO_SUFFIX:
        raise ValueError(f"HOLO input must be a {HOLO_SUFFIX} file:\n{holo_path}")
    try:
        mode = holo_path.stat().st_mode
    except (FileNotFoundError, NotADirectoryError) as exc:
        raise FileNotFoundError(f"HOLO input does not exist:\n{holo_path}") from exc
    if not stat.S_ISREG(mode):
        raise ValueError(f"HOLO input must be a file:\n{holo_path}")
