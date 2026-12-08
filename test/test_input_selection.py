"""Input selection retains each run's directory across GUI entry points."""

from app_settings import UserSettings

import os
import tkinter as tk
from collections import deque
from pathlib import Path
from threading import Event
from time import monotonic, sleep
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest
from test_run_service import _descriptor, _write_input

from input_output.runs.inputs import batch_root as _batch_root
from input_output.runs.inputs import iter_input_probes
from input_output.output_manager import _relative_to_batch
from pipeline_engine.execution.run_service import (
    execute_run,
    resolve_run_spec,
)
from ui.controllers.input import InputController
from ui.controllers.run import RunController
from ui.services import TkFileDialogService


class _Var:
    def __init__(self, value=""):
        self.value = value

    def get(self):
        return self.value

    def set(self, value):
        self.value = value


@pytest.fixture(scope="module", autouse=True)
def tcl_interpreter():
    try:
        return tk.Tcl()
    except tk.TclError as exc:
        pytest.skip(f"Tcl runtime is unavailable: {exc}")


def _app():
    callbacks = deque()
    app = SimpleNamespace(
        _synchronizing_holo_input_var=False,
        holo_input_var=_Var(), minimal_holo_input_path_var=_Var(),
        holo_hd_status_var=_Var(), holo_dv_status_var=_Var(),
        _muted_fg="muted", _error_color="error", _success_color="success",
        progress_controller=Mock(),
        ui_services=SimpleNamespace(dialogs=Mock(), file_dialogs=Mock()),
        settings=SimpleNamespace(last_input_directory=None, save=Mock()),
        settings_controller=Mock(),
        after=lambda _delay, callback: callbacks.append(callback) or callback,
        after_cancel=callbacks.remove,
        callbacks=callbacks,
    )
    app.input_controller = InputController(app)
    return app


def _poll_until(app, predicate):
    deadline = monotonic() + 5
    while not predicate():
        assert monotonic() < deadline, "Timed out waiting for input discovery"
        if app.callbacks:
            app.callbacks.popleft()()
        sleep(0.001)


def _finish_discovery(app):
    _poll_until(app, lambda: not app.input_controller.discovering)


def _inputs(tmp_path):
    first = _write_input(tmp_path / "drive Z" / "260618", "same_stem")
    second = _write_input(tmp_path / "drive Y" / "260129", "same_stem")
    return first, second


def _check_run_selection(app, holos):
    _finish_discovery(app)
    assert app.input_controller.selected_holo_paths() == list(holos)
    app.input_controller.update_minimal_path_labels()
    assert app.holo_hd_status_var.get() == "Found 2/2 HD"
    assert app.holo_dv_status_var.get() == "Found 2/2 DV"
    spec = resolve_run_spec(input_paths=app.input_controller.selected_holo_paths(),
                            target_names=["sample"], pipelines=[_descriptor()], settings=UserSettings(values={}))
    assert [item.input_layout.holo_path for item in spec.requests] == list(holos)
    assert [item.output_manager.layout.ef_dir for item in spec.requests] == [
        holo.parent / holo.stem / f"{holo.stem}_EF" for holo in holos
    ]
    return spec


def test_popup_preserves_each_returned_file_path(tmp_path):
    holos = _inputs(tmp_path)
    app = _app()
    app.ui_services.file_dialogs.askopenfilenames.return_value = tuple(map(str, holos))
    controller = RunController.__new__(RunController)
    controller.app = app
    controller.choose_holo_file()
    _check_run_selection(app, holos)
    app.ui_services.file_dialogs.askopenfilenames.assert_called_once_with(
        filetypes=[("HOLO or path list", "*.holo *.txt"), ("All files", "*.*")],
        initialdir=os.getcwd(), title="Select .holo file(s) or one .txt path list",
    )
    app.ui_services.dialogs.showerror.assert_not_called()


def test_file_dialog_service_delegates_to_the_native_tk_dialog():
    with patch("ui.services.filedialog.askopenfilenames", return_value=("scan.holo",)) as native:
        result = TkFileDialogService().askopenfilenames(title="Select files")
    assert result == ("scan.holo",)
    native.assert_called_once_with(title="Select files")


def test_folder_dialog_service_delegates_to_the_native_tk_dialog():
    with patch("ui.services.filedialog.askdirectory", return_value="folder") as native:
        result = TkFileDialogService().askdirectory(title="Select folder", mustexist=True)
    assert result == "folder"
    native.assert_called_once_with(title="Select folder", mustexist=True)


def test_multi_folder_service_uses_the_windows_picker():
    with (
        patch("ui.services.sys.platform", "win32"),
        patch("ui.windows_folder_dialog.askdirectories", return_value=("one", "two")) as native,
    ):
        options = {"title": "Select folders", "initialdir": "start", "parent": object()}
        assert TkFileDialogService().askdirectories(**options) == ("one", "two")
    native.assert_called_once_with(**options)


@pytest.mark.parametrize("selected,expected", [("folder", ("folder",)), ("", ())])
def test_multi_folder_service_keeps_the_tk_fallback_on_other_platforms(selected, expected):
    with (
        patch("ui.services.sys.platform", "linux"),
        patch("ui.services.filedialog.askdirectory", return_value=selected) as native,
    ):
        assert TkFileDialogService().askdirectories(title="Folders") == expected
    native.assert_called_once_with(title="Folders")


def test_multiple_folder_selection_expands_and_deduplicates_all_inputs(tmp_path):
    first, second = _inputs(tmp_path)
    app = _app()
    app.input_controller.assign_holo_input_paths([first])
    app.ui_services.file_dialogs.askdirectories.return_value = (
        str(first.parent), str(second.parent.parent), str(second.parent),
    )
    controller = RunController.__new__(RunController)
    controller.app = app
    controller.choose_holo_folder()
    _check_run_selection(app, [first, second])
    app.settings.save.assert_called_once_with()
    assert app.settings.last_input_directory == first.parent.parent
    app.ui_services.dialogs.showwarning.assert_not_called()


def test_failed_native_folder_picker_preserves_selection_and_location(tmp_path):
    first, _ = _inputs(tmp_path)
    app = _app()
    app.input_controller.assign_holo_input_paths([first])
    app.ui_services.file_dialogs.askdirectories.side_effect = OSError("native dialog failed")
    controller = RunController.__new__(RunController)
    controller.app = app
    controller.choose_holo_folder()
    _finish_discovery(app)
    assert app.input_controller.selected_holo_paths() == [first]
    app.settings.save.assert_not_called()
    app.ui_services.dialogs.showerror.assert_called_once()


@pytest.mark.parametrize("folder_first", [False, True])
def test_native_file_and_recursive_folder_selections_coexist(tmp_path, folder_first):
    first, second = _inputs(tmp_path)
    app = _app()
    controller = RunController.__new__(RunController)
    controller.app = app
    app.ui_services.file_dialogs.askopenfilenames.return_value = (str(first),)
    # The selected folder contains the second run one directory below it.
    app.ui_services.file_dialogs.askdirectories.return_value = (str(second.parent.parent),)
    if folder_first:
        controller.choose_holo_folder()
        controller.choose_holo_file()
    else:
        controller.choose_holo_file()
        controller.choose_holo_folder()
    expected = [second, first] if folder_first else [first, second]
    _check_run_selection(app, expected)
    controller.choose_holo_folder()  # Overlapping selections must not duplicate runs.
    _check_run_selection(app, expected)
    app.ui_services.file_dialogs.askdirectories.assert_called_with(
        parent=app,
        initialdir=str(first.parent if folder_first else second.parent.parent),
        title="Select folders containing .holo files or HD/DV runs (including subfolders)",
        mustexist=True,
    )
    app.ui_services.dialogs.showwarning.assert_not_called()


@pytest.mark.parametrize("empty_folder", [False, True])
def test_cancelled_or_empty_folder_choice_preserves_selected_files(tmp_path, empty_folder):
    holos = _inputs(tmp_path)
    app = _app()
    app.input_controller.assign_holo_input_paths(holos)
    folder = tmp_path / "empty"
    folder.mkdir()
    app.ui_services.file_dialogs.askdirectories.return_value = (
        (str(folder),) if empty_folder else ()
    )
    controller = RunController.__new__(RunController)
    controller.app = app
    controller.choose_holo_folder()
    _finish_discovery(app)
    assert app.input_controller.selected_holo_paths() == list(holos)
    assert app.progress_controller.log_run_batch.call_count == int(empty_folder)


def test_clear_resets_the_combined_selection(tmp_path):
    app = _app()
    app.input_controller.assign_holo_input_paths(_inputs(tmp_path))
    controller = RunController.__new__(RunController)
    controller.app = app
    controller.clear_holo_inputs()
    app.input_controller.update_minimal_path_labels()
    assert app.input_controller.selected_holo_paths() == []
    assert app.holo_hd_status_var.get() == app.holo_dv_status_var.get() == ""


@pytest.mark.parametrize("has_marker", [False, True])
def test_folder_after_clear_skips_placeholder_without_a_run_folder(tmp_path, has_marker):
    folder = tmp_path / "acquisitions"
    holo = _write_input(folder, "scan")
    expected_input = holo
    if not has_marker:
        holo.unlink()
        expected_input = folder / holo.stem
    placeholder = folder / "scna.holo"
    placeholder.touch()
    app = _app()
    app.ui_services.file_dialogs.askopenfilenames.return_value = (str(placeholder),)
    app.ui_services.file_dialogs.askdirectories.return_value = (str(folder),)
    controller = RunController.__new__(RunController)
    controller.app = app

    controller.choose_holo_file()
    _finish_discovery(app)
    assert app.holo_hd_status_var.get() == "HD not found"
    assert app.holo_dv_status_var.get() == "DV not found"

    controller.clear_holo_inputs()
    assert app.input_controller.run_snapshot() == ((), False, 0)
    assert app.holo_input_var.get() == ""
    assert app.holo_hd_status_var.get() == app.holo_dv_status_var.get() == ""

    controller.choose_holo_folder()
    _finish_discovery(app)
    assert app.holo_hd_status_var.get() == "HD found"
    assert app.holo_dv_status_var.get() == "DV found"
    assert app.input_controller.selected_holo_paths() == [expected_input]
    ready, _, skipped = app.input_controller.run_snapshot()
    assert [item.layout.input_path for item in ready] == [expected_input]
    assert skipped == 0


def test_file_and_folder_pickers_resolve_a_marker_inside_its_run_folder(tmp_path):
    marker = _write_input(tmp_path, "scan")
    folder = tmp_path / marker.stem
    holo = marker.rename(folder / marker.name)
    app = _app()
    app.ui_services.file_dialogs.askopenfilenames.return_value = (str(holo),)
    app.ui_services.file_dialogs.askdirectories.return_value = (str(folder),)
    controller = RunController.__new__(RunController)
    controller.app = app

    controller.choose_holo_file()
    _finish_discovery(app)
    selected = app.input_controller.run_snapshot()
    assert len(selected[0]) == 1

    controller.clear_holo_inputs()
    controller.choose_holo_folder()
    controller.choose_holo_file()
    _finish_discovery(app)
    assert app.input_controller.run_snapshot() == selected
    assert app.input_controller.selected_holo_paths() == [holo]
    assert app.holo_hd_status_var.get() == "HD found"
    assert app.holo_dv_status_var.get() == "DV found"


def test_text_lists_remain_a_standalone_input_when_adding_files_or_folders(tmp_path):
    first, second = _inputs(tmp_path)
    path_list = tmp_path / "inputs.txt"
    path_list.write_text(str(second), encoding="utf-8")
    app = _app()
    app.input_controller.add_holo_input_paths([first])
    app.input_controller.add_holo_input_paths([path_list])
    _finish_discovery(app)
    assert app.input_controller.selected_holo_paths() == [path_list]
    app.input_controller.add_holo_input_paths([second.parent])
    _finish_discovery(app)
    assert app.input_controller.selected_holo_paths() == [second]
    with pytest.raises(ValueError, match="by itself"):
        app.input_controller.add_holo_input_paths([first, path_list])
    assert app.input_controller.selected_holo_paths() == [second]


def test_popup_cancel_keeps_previous_selection(tmp_path):
    holos = _inputs(tmp_path)
    app = _app()
    app.input_controller.assign_holo_input_paths(holos)
    app.ui_services.file_dialogs.askopenfilenames.return_value = ()
    controller = RunController.__new__(RunController)
    controller.app = app
    controller.choose_holo_file()
    _finish_discovery(app)
    assert app.input_controller.selected_holo_paths() == list(holos)


@pytest.mark.parametrize("last_picker", ["file", "folder"])
def test_last_picker_directory_survives_appending_clear_and_restart(tmp_path, last_picker):
    first, second = _inputs(tmp_path)
    settings_path = tmp_path / "settings.json"
    app = _app()
    app.settings = UserSettings(path=settings_path)
    controller = RunController.__new__(RunController)
    controller.app = app
    app.ui_services.file_dialogs.askopenfilenames.return_value = (str(first),)
    controller.choose_holo_file()
    if last_picker == "file":
        app.ui_services.file_dialogs.askopenfilenames.return_value = (str(second),)
        controller.choose_holo_file()
        expected = second.parent
    else:
        expected = second.parent.parent
        app.ui_services.file_dialogs.askdirectories.return_value = (str(expected),)
        controller.choose_holo_folder()
    _finish_discovery(app)
    assert app.input_controller.selected_holo_paths() == [first, second]
    app.ui_services.file_dialogs.askopenfilenames.return_value = ()
    controller.choose_holo_file()
    assert app.ui_services.file_dialogs.askopenfilenames.call_args.kwargs["initialdir"] == (
        str(expected)
    )
    controller.clear_holo_inputs()
    controller.choose_holo_file()
    assert app.ui_services.file_dialogs.askopenfilenames.call_args.kwargs["initialdir"] == (
        str(expected)
    )

    restarted = _app()
    restarted.settings = UserSettings(path=settings_path)
    controller = RunController.__new__(RunController)
    controller.app = restarted
    restarted.ui_services.file_dialogs.askdirectories.return_value = ()
    controller.choose_holo_folder()
    assert restarted.ui_services.file_dialogs.askdirectories.call_args.kwargs["initialdir"] == (
        str(expected)
    )
    assert restarted.settings.last_input_directory == expected


@pytest.mark.parametrize("has_selection", [False, True])
def test_unavailable_remembered_directory_falls_back(tmp_path, has_selection):
    app = _app()
    app.settings = UserSettings(path=tmp_path / "settings.json")
    app.settings.save({"last_input_directory": str(tmp_path / "unavailable")})
    expected = Path.cwd()
    if has_selection:
        first, _ = _inputs(tmp_path)
        app.input_controller.assign_holo_input_paths([first])
        expected = first.parent
    app.ui_services.file_dialogs.askopenfilenames.return_value = ()
    controller = RunController.__new__(RunController)
    controller.app = app
    controller.choose_holo_file()
    assert app.ui_services.file_dialogs.askopenfilenames.call_args.kwargs["initialdir"] == (
        str(expected)
    )


def test_input_selection_still_works_when_saving_the_directory_fails(tmp_path):
    first, _ = _inputs(tmp_path)
    app = _app()
    app.settings.save.side_effect = OSError("read only")
    app.ui_services.file_dialogs.askopenfilenames.return_value = (str(first),)
    controller = RunController.__new__(RunController)
    controller.app = app
    controller.choose_holo_file()
    _finish_discovery(app)
    assert app.input_controller.selected_holo_paths() == [first]
    app.settings_controller.show_settings_warning.assert_called_once()
    controller.clear_holo_inputs()
    app.ui_services.file_dialogs.askopenfilenames.return_value = ()
    controller.choose_holo_file()
    assert app.ui_services.file_dialogs.askopenfilenames.call_args.kwargs["initialdir"] == (
        str(first.parent)
    )


@pytest.mark.parametrize("kind", ["files", "folders", "mixed"])
def test_drop_handles_multiple_locations_folders_and_tcl_paths_with_spaces(
    tmp_path, kind, tcl_interpreter,
):
    first, second = _inputs(tmp_path)
    dropped = {"files": [first, second], "folders": [first.parent, second.parent],
               "mixed": [first, second.parent, first.parent]}[kind]
    app = _app()
    app.tk = tcl_interpreter
    event = SimpleNamespace(data=" ".join("{" + str(path) + "}" for path in dropped))
    app.input_controller.on_input_drop(event)
    _check_run_selection(app, [first, second])
    app.ui_services.dialogs.showwarning.assert_not_called()


def test_quoted_txt_and_manual_selection_execute_the_same_independent_runs(tmp_path):
    first, second = _inputs(tmp_path)
    input_list = tmp_path / "inputs.txt"
    input_list.write_text(f'"{first}"\n"{second}"\n', encoding="utf-8")
    manual = resolve_run_spec(input_paths=[first, second], target_names=["sample"],
                              pipelines=[_descriptor()], settings=UserSettings(values={}))
    listed = resolve_run_spec(input_paths=[input_list], target_names=["sample"],
                              pipelines=[_descriptor()], settings=UserSettings(values={}))
    assert [request.input_layout for request in manual.requests] == [
        request.input_layout for request in listed.requests
    ]
    result = execute_run(listed)
    assert result.succeeded, result.failures
    assert len(result.outputs) == 2
    assert result.outputs[0] != result.outputs[1]


@pytest.mark.parametrize("proceed", [False, True])
def test_run_during_discovery_uses_the_confirmed_snapshot(tmp_path, monkeypatch, proceed):
    first, second = _inputs(tmp_path)
    missing = tmp_path / "missing.holo"
    missing.touch()
    path_list = tmp_path / "inputs.txt"
    path_list.write_text(f'"{first}"\n"{missing}"\n"{second}"\n', encoding="utf-8")
    release = Event()

    def gated_scan(paths, **kwargs):
        records = iter_input_probes(paths, **kwargs)
        yield next(records)
        assert release.wait(5)
        yield from records

    monkeypatch.setattr("ui.controllers.input.iter_input_probes", gated_scan)
    app = _app()
    app.settings = UserSettings(values={})
    app.pipeline_catalog = {"sample": _descriptor()}
    app.pipeline_library_controller = Mock()
    app.pipeline_library_controller.selected_target_pipeline_names.return_value = ["sample"]
    app.pipeline_library_controller.selected_pipeline_options.return_value = {}
    controller = RunController.__new__(RunController)
    controller.app = app
    controller.start_pipeline_thread = Mock()
    app.input_controller.add_holo_input_paths([path_list])
    try:
        _poll_until(app, lambda: app.holo_hd_status_var.get().startswith("Found 1/1 HD"))
        assert app.input_controller.discovering
        assert "scanning" in app.holo_dv_status_var.get()

        def finish_while_prompt_is_open(*_args):
            release.set()
            _finish_discovery(app)
            return proceed

        app.ui_services.dialogs.askokcancel.side_effect = finish_while_prompt_is_open
        controller.run_process()
    finally:
        release.set()

    app.ui_services.dialogs.askokcancel.assert_called_once()
    if proceed:
        options = controller.start_pipeline_thread.call_args.args[0]
        assert [item.layout.holo_path for item in options["discovered_inputs"]] == [first]
    else:
        controller.start_pipeline_thread.assert_not_called()
    assert app.holo_hd_status_var.get() == "Found 2/3 HD: missing missing"
    options = controller._collect_run_options()
    assert [item.layout.holo_path for item in options["discovered_inputs"]] == [first, second]


@pytest.mark.skipif(os.name != "nt", reason="Windows drive-letter semantics")
def test_output_routing_keeps_different_drive_prefixes_without_a_common_parent():
    holos = [Path("Z:/260618/same_stem.holo"), Path("Y:/260129/same_stem.holo")]
    batch_root = _batch_root(holos)
    assert [_relative_to_batch(holo, batch_root) for holo in holos] == [
        Path("Z/260618/same_stem.holo"), Path("Y/260129/same_stem.holo"),
    ]
