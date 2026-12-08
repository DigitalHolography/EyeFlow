"""Controller for selected input paths and drag-and-drop."""

from __future__ import annotations

import tkinter as tk
from collections import deque
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from queue import Empty, SimpleQueue
from threading import Event, Thread

from input_output.runs.inputs import INPUT_LIST_SUFFIX, iter_input_probes
from input_output.runs.layout import HoloRunInputs

from ..services import services_for

try:
    from tkinterdnd2 import DND_FILES
except ImportError:  # optional dependency
    DND_FILES = None

CONFIG_SUFFIX = ".json"
_SCAN_POLL_MS = 30
_MANUAL_INPUT_DELAY_MS = 250
_STATUS_SAMPLE_SIZE = 3


@dataclass
class _Scan:
    events: SimpleQueue[HoloRunInputs | str | None] = field(default_factory=SimpleQueue)
    cancelled: Event = field(default_factory=Event)


def _scan_inputs(paths: tuple[Path, ...], seen: set[str], scan: _Scan) -> None:
    def report_error(exc: Exception) -> None:
        scan.events.put(str(exc))

    try:
        for result in iter_input_probes(
            paths, recurse=True, seen=seen, should_stop=scan.cancelled.is_set, on_error=report_error,
        ):
            if scan.cancelled.is_set():
                break
            scan.events.put(result)
    except Exception as exc:
        report_error(exc)
    finally:
        scan.events.put(None)


class InputController:
    def __init__(self, app) -> None:
        self.app = app
        self._pending: deque[tuple[Path, ...]] = deque()
        self._scan: _Scan | None = None
        self._manual_after: str | None = None
        self._seen: set[str] = set()
        self._results: list[HoloRunInputs] = []
        self._ready: list[HoloRunInputs] = []
        self._found = [0, 0]
        self._missing_names: tuple[list[str], list[str]] = ([], [])
        self._last_scan_error = ""
        self._first_source: Path | None = None
        self._list_path: Path | None = None

    def on_holo_input_changed(self, *_args) -> None:
        if self.app._synchronizing_holo_input_var:
            return
        self._clear_selection()
        path = self.path_from_var(self.app.holo_input_var.get() or "")
        self._first_source = path
        if path is not None:
            self._manual_after = self.app.after(
                _MANUAL_INPUT_DELAY_MS, lambda: self._start_manual_scan(path),
            )
        self.update_minimal_path_labels()

    def _start_manual_scan(self, path: Path) -> None:
        self._manual_after = None
        self.assign_holo_input_paths([path])

    def path_from_var(self, raw_value: str) -> Path | None:
        value = raw_value.strip()
        if not value:
            return None
        path = Path(value).expanduser()
        return path if path.is_absolute() else Path.cwd() / path

    def set_holo_input_var(self, value: str) -> None:
        self.app._synchronizing_holo_input_var = True
        try:
            self.app.holo_input_var.set(value)
        finally:
            self.app._synchronizing_holo_input_var = False

    def selected_holo_paths(self) -> list[Path]:
        if self._list_path is not None:
            return [self._list_path]
        return [item.layout.input_path for item in self._results]

    def selected_holo_path(self) -> Path | None:
        if self._list_path is not None:
            return self._list_path
        return self._results[0].layout.input_path if self._results else self._first_source

    def assign_holo_input_paths(self, input_paths: Sequence[Path]) -> None:
        self._select(input_paths, replace=True)

    def _select(self, input_paths: Sequence[Path], *, replace: bool, folders: bool = False) -> None:
        paths = tuple(self._normalize_path(path) for path in input_paths)
        lists = [path for path in paths if not folders and path.suffix.lower() == INPUT_LIST_SUFFIX]
        if lists and len(paths) != 1:
            raise ValueError("Select one .txt path list by itself, or select .holo files and folders.")
        if replace or lists or self._list_path is not None or self._manual_after is not None:
            self._clear_selection()
        if paths:
            self._first_source = self._first_source or paths[0]
            self._list_path = lists[0] if lists else None
            self._last_scan_error = ""
            self._pending.append(paths)
            self._start_next_scan()
        self._update_input_display()
        self.apply_input_defaults()

    def _clear_selection(self) -> None:
        self.cancel_discovery()
        self._seen = set()
        self._results.clear()
        self._ready.clear()
        self._found[:] = [0, 0]
        for names in self._missing_names:
            names.clear()
        self._last_scan_error = ""
        self._first_source = None
        self._list_path = None

    def cancel_discovery(self) -> None:
        if self._manual_after is not None:
            self.app.after_cancel(self._manual_after)
            self._manual_after = None
        if self._scan is not None:
            self._scan.cancelled.set()
            self._scan = None
        self._pending.clear()

    @property
    def discovering(self) -> bool:
        return self._scan is not None or self._manual_after is not None

    def run_snapshot(self) -> tuple[tuple[HoloRunInputs, ...], bool, int]:
        return tuple(self._ready), self.discovering, len(self._results) - len(self._ready)

    def _start_next_scan(self) -> None:
        if self._scan is not None or not self._pending:
            return
        scan = self._scan = _Scan()
        Thread(
            target=_scan_inputs, args=(self._pending.popleft(), self._seen, scan),
            name="EyeFlowInputDiscovery", daemon=True,
        ).start()
        self.app.after(_SCAN_POLL_MS, lambda: self._drain_scan(scan))

    def _drain_scan(self, scan: _Scan) -> None:
        if self._scan is not scan:
            return
        messages = []
        for _ in range(128):
            try:
                item = scan.events.get_nowait()
            except Empty:
                break
            if item is None:
                self._scan = None
                self._start_next_scan()
                break
            if isinstance(item, str):
                self._last_scan_error = item
                messages.append(f"[WARNING] Input discovery skipped {item}")
                continue
            self._results.append(item)
            if item.ready:
                self._ready.append(item)
            else:
                messages.append(f"[WARNING] Skipping {item.layout.input_path}\n" + "\n".join(item.errors))
            for index, path in enumerate((item.hd_h5, item.dv_h5)):
                if path is not None:
                    self._found[index] += 1
                elif len(self._missing_names[index]) < _STATUS_SAMPLE_SIZE:
                    self._missing_names[index].append(item.layout.stem)
        if messages:
            self.app.progress_controller.log_run_batch(messages)
        self._update_input_display()
        if self._scan is scan:
            self.app.after(_SCAN_POLL_MS, lambda: self._drain_scan(scan))

    def _update_input_display(self) -> None:
        path = self.selected_holo_path()
        value = str(path) if path is not None else ""
        if self._list_path is None and len(self._results) > 1:
            value += f" (+{len(self._results) - 1} more)"
        if self.app.holo_input_var.get() != value:
            self.set_holo_input_var(value)
        self.update_minimal_path_labels()

    def reference_holo_tooltip_text(self) -> str:
        return (
            "Add .holo files or folders using the native Windows dialogs. "
            "Use Ctrl/Shift to select multiple folders. "
            "Folders are searched recursively for acquisitions. "
            "A .holo file found in a folder scan needs a matching run directory. "
            "Clear starts a new selection. "
            "A .txt list replaces the current selection."
        )

    def add_holo_input_paths(self, input_paths: Sequence[Path], *, folders: bool = False) -> None:
        """Combine file/folder selections, keeping a text list as a sole input."""
        self._select(input_paths, replace=False, folders=folders)

    def install_drop_targets(self) -> None:
        if DND_FILES is None:
            return
        for widget in (
            self.app,
            self.app.minimal_view,
            self.app.advanced_view,
            self.app.run_tab,
            self.app.pipeline_library_tab,
        ):
            self.register_drop_target(widget)

        slot_widgets = (
            getattr(self.app, "minimal_holo_browse_button", None),
            getattr(self.app, "minimal_holo_input_path_label", None),
            getattr(self.app, "holo_input_entry", None),
            getattr(self.app, "holo_browse_button", None),
        )
        for widget in slot_widgets:
            if widget is not None:
                self.register_drop_target(widget, "holo")

    def register_drop_target(
        self,
        widget: tk.Misc,
        slot_hint: str | None = None,
    ) -> None:
        if DND_FILES is None:
            return
        try:
            widget.drop_target_register(DND_FILES)
            widget.dnd_bind(
                "<<Drop>>",
                lambda event, target_slot=slot_hint: self.on_input_drop(
                    event, slot_hint=target_slot
                ),
            )
        except (AttributeError, tk.TclError):
            pass

    def handle_dropped_paths(
        self,
        dropped_paths: Sequence[Path],
        *,
        slot_hint: str | None = None,
    ) -> bool:
        del slot_hint
        cleaned_paths = self._clean_drop_values(dropped_paths)
        config_paths = [
            path
            for path in cleaned_paths
            if path.suffix.lower() == CONFIG_SUFFIX
        ]
        if config_paths:
            if len(cleaned_paths) != 1:
                services_for(self.app).dialogs.showwarning(
                    "Unsupported drop",
                    "Drop one .json configuration file by itself.",
                )
                return True
            self.app.settings_controller.load_config_file(config_paths[0])
            return True

        if not cleaned_paths:
            return False
        try:
            self.assign_holo_input_paths(cleaned_paths)
        except ValueError as exc:
            services_for(self.app).dialogs.showwarning("Input selection", str(exc))
        return True

    def on_input_drop(self, event, *, slot_hint: str | None = None) -> None:
        raw_data = getattr(event, "data", "")
        try:
            dropped_values = self.app.tk.splitlist(raw_data)
        except tk.TclError:
            dropped_values = (raw_data,)

        dropped_paths = [Path(value) for value in dropped_values if value]
        if self.handle_dropped_paths(dropped_paths, slot_hint=slot_hint):
            return

        services_for(self.app).dialogs.showwarning(
            "Unsupported drop",
            "Drop .holo files and/or folders containing .holo files, "
            "one .txt path list, or one .json configuration file.",
        )

    def update_minimal_path_labels(self) -> None:
        path = self.selected_holo_path()
        value = str(path) if path is not None else "No input selected"
        total = len(self._results)
        if self._list_path is None and total > 1:
            value += f" (+{total - 1} more)"
        self.app.minimal_holo_input_path_var.set(value)
        statuses = []
        for label, found, missing in zip(("HD", "DV"), self._found, self._missing_names):
            if self.discovering:
                text = f"Found {found}/{total} {label} (scanning…)"
                color = self.app._muted_fg
            elif total:
                text = found_status_text(label, found, total, missing)
                color = self.app._success_color if found == total else self.app._error_color
            else:
                text = ""
                color = self.app._muted_fg
            statuses.append((text, color))
        (hd_text, hd_color), (dv_text, dv_color) = statuses
        if self._last_scan_error and not self.discovering:
            if total == 0:
                hd_text = "No acquisitions found. See the run log."
                hd_color = self.app._error_color
            else:
                self.app.minimal_holo_input_path_var.set(value + " (scan issues in run log)")
        self.set_shared_holo_status(
            hd_text=hd_text, hd_color=hd_color, dv_text=dv_text, dv_color=dv_color,
        )

    def set_shared_holo_status(
        self,
        *,
        hd_text: str,
        hd_color: str,
        dv_text: str,
        dv_color: str,
    ) -> None:
        self.app.holo_hd_status_var.set(hd_text)
        self.app.holo_dv_status_var.set(dv_text)
        self.set_holo_status_rows_visible(bool(hd_text or dv_text))
        for label_name, color in (
            ("minimal_holo_hd_status_label", hd_color),
            ("minimal_holo_dv_status_label", dv_color),
            ("holo_hd_status_label", hd_color),
            ("holo_dv_status_label", dv_color),
        ):
            label = getattr(self.app, label_name, None)
            if label is not None:
                label.configure(fg=color)

    def set_holo_status_rows_visible(self, visible: bool) -> None:
        for frame_name in ("minimal_holo_status_frame", "holo_status_frame"):
            frame = getattr(self.app, frame_name, None)
            if frame is None:
                continue
            if visible:
                frame.grid()
            else:
                frame.grid_remove()

    def apply_input_defaults(self) -> None:
        if not getattr(self.app, "_pipeline_run_active", False):
            self.app.progress_controller.reset_progress()
            self.app.progress_controller.set_minimal_status("Ready.")

    def _normalize_path(self, input_path: Path) -> Path:
        path = input_path.expanduser()
        return path if path.is_absolute() else Path.cwd() / path

    def _clean_drop_values(self, dropped_paths: Sequence[Path]) -> list[Path]:
        cleaned_paths: list[Path] = []
        for dropped_path in dropped_paths:
            cleaned = str(dropped_path).strip().strip("{}")
            if cleaned:
                cleaned_paths.append(Path(cleaned).expanduser())
        return cleaned_paths

def found_status_text(
    label: str,
    found_count: int,
    total_count: int,
    missing_stems: Sequence[str],
) -> str:
    if total_count == 1:
        return f"{label} found" if found_count else f"{label} not found"
    text = f"Found {found_count}/{total_count} {label}"
    if missing_stems:
        text += ": missing " + ", ".join(missing_stems)
        extra = total_count - found_count - len(missing_stems)
        if extra > 0:
            text += f" (+{extra} more)"
    return text
