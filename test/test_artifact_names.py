"""Artifact naming, archive contents, and migration of existing results."""

import zipfile

import pytest

from input_output.archives.zip_archive import write_zip_artifact
from scripts.migrate_artifacts import migrate_artifacts
from input_output.runs.layout import HoloRunLayout
from input_output.output_manager import OutputManager, OutputType
from input_output.writers.artifact_names import prefixed_artifact_path


@pytest.mark.parametrize("kind", [OutputType.PNG, OutputType.EPS, OutputType.GIF])
def test_manager_names_workflow_images_once_even_in_nested_folders(tmp_path, kind):
    shared = OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.v2.holo"))
    manager = shared.for_artifact_namespace("moments", suffix="moments")
    stem, extension = "scan.v2_plot_moments", kind.value
    expected = manager.dir_for(kind) / "nested" / f"{stem}.{extension}"
    assert manager.path_for(kind, f"nested/plot.{extension}") == expected
    assert manager.path_for(kind, f"nested/{stem}.{extension}") == expected
    assert manager.path_for(kind, f"nested\\plot.{extension}") == expected
    assert manager.path_for(kind).name == f"scan.v2_output_moments.{extension}"
    relocated = manager.for_artifact_namespace("bandratio")
    assert relocated.path_for(kind, f"plot.{extension}") == relocated.dir_for(kind) / f"{stem}.{extension}"
    assert shared.path_for(kind, f"plot.{extension}").name == f"scan.v2_plot.{extension}"
    assert manager.path_for(OutputType.AVI, "plot.avi").name == "scan.v2_plot.avi"
    assert manager.path_for(OutputType.H5).name == "scan.v2_EF.h5"


def test_zip_artifact_writer_names_published_archive_and_preserves_members(tmp_path):
    filename = "outputs.zip"
    tree = tmp_path / "tree"
    tree.mkdir()
    (tree / "scan_plot.png").write_bytes(b"plot")
    archive = write_zip_artifact(tree, tmp_path / filename, stem="scan")
    assert archive == prefixed_artifact_path(tmp_path / filename, "scan")
    with zipfile.ZipFile(archive) as contents:
        assert contents.read("scan_plot.png") == b"plot"
    assert not list(tmp_path.glob(".*eyeflow-staging-*"))


def test_migration_detects_collision_before_renaming_anything(tmp_path):
    root = tmp_path / "scan_EF"
    root.mkdir()
    (root / "first.png").write_bytes(b"first")
    (root / "plot.png").write_bytes(b"original")
    (root / "scan_plot.png").write_bytes(b"collision")
    with pytest.raises(FileExistsError, match="overwrite"):
        migrate_artifacts(root)
    assert (root / "first.png").read_bytes() == b"first"
    assert (root / "plot.png").read_bytes() == b"original"
    assert (root / "scan_plot.png").read_bytes() == b"collision"
