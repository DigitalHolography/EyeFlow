"""Output serialization must preserve metadata and publish atomically."""

from app_settings import UserSettings

from pathlib import Path

import h5py
import numpy as np
import pytest

from input_output.writers.h5_initialization import _copy_source_object
from pipeline_engine.output.output_model import OutputModel, OutputImmutableError, OutputOwnershipError, OutputPathConflictError
from pipeline_engine.data.storage import ProductStorage, segment_map_scratch_options


def test_finalization_snapshot_preserves_the_dataset_acceptance_boundary(tmp_path):
    from dataclasses import FrozenInstanceError

    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "output.h5")
        with model.checkpoint():
            model.create_dataset("accepted", data=7)
        model.create_dataset("provisional", data=9)
        model.require_group("FinalMetadata").attrs["status"] = "partial"
        snapshot = model.finalization_snapshot()
        assert snapshot.dataset_paths == ("accepted",)
        assert dict(snapshot.groups)["FinalMetadata"].attrs["status"] == "partial"
        assert not model.records["provisional"].committed
        with pytest.raises(FrozenInstanceError):
            snapshot.dataset_paths = ("provisional",)
        with model.checkpoint():
            with pytest.raises(RuntimeError, match="active output transaction"):
                model.finalization_snapshot()


def test_incremental_dense_shape_is_sparse_atomic_immutable_and_reused(tmp_path):
    """A 1 TiB logical output needs only its two written chunks, never dense RAM."""
    import psutil
    from data_manager import DataManager
    from input_output.writers.h5 import write_value_dataset
    from input_output.schema.output_payload import DatasetValue

    process = psutil.Process()
    before = process.memory_info().rss
    shape = (1024, 1024, 1024, 256)
    options = {"chunks": (2, 2, 2, 1), "compression": "gzip", "compression_opts": 4, "shuffle": True}
    values = np.array([0., -0., np.nan, np.inf, -np.inf, 1., 2., 3.], np.float32).reshape(2, 2, 2)
    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "sparse.h5")
        data = DataManager(storage)
        with model.checkpoint(owner="producer"):
            with model.build_arrays() as allocate:
                array = allocate(shape, h5_options=options)
                with pytest.raises(RuntimeError, match="Unfinished"):
                    data.accept(array)
                array[:2, :2, :2, 0] = values
                array[-2:, -2:, -2:, -1] = values
            accepted = data.read(data.accept(array))
            write_value_dataset(model, "Shared/Maps", DatasetValue(accepted, {"unit": "pixels"}, options))
        assert storage.store(accepted) == array.reference
        assert not storage.metrics.snapshot().get("npy_writes", 0)
        with pytest.raises(MemoryError, match="bounded slices"):
            np.asarray(accepted)
        with pytest.raises(OutputImmutableError), model.writing_as("producer"):
            model["Shared/Maps"][0, 0, 0, 0] = 42
        with pytest.raises(RuntimeError, match="construction failed"), model.checkpoint(owner="producer"):
            with model.build_arrays() as allocate:
                broken = allocate(shape, h5_options=options)
                broken[:2, :2, :2, 0] = values
                broken_path = broken._reference.path
                raise RuntimeError("construction failed")
        assert not Path(broken_path).exists()
        model.publish()
        with h5py.File(model.filename) as output:
            dataset = output["Shared/Maps"]
            assert dataset.shape == shape and dataset.dtype == np.dtype(np.float32)
            assert dataset.id.get_num_chunks() == 2
            assert dataset[:2, :2, :2, 0].tobytes() == values.tobytes()
            assert dataset[100:102, 100:102, 100:102, 99].tobytes() == np.full((2, 2, 2), np.nan, np.float32).tobytes()
            assert dataset.attrs["unit"] == "pixels"
            assert dataset.compression_opts == 4 and dataset.shuffle
        assert Path(model.filename).stat().st_size < 128 * 1024
        assert process.memory_info().rss - before < 64 * 2**20


@pytest.mark.parametrize(("shape", "index", "chunks"), [
    ((4, 17, 181, 181), (2,), (1, 16, 181, 32)),
    ((2, 3, 17, 181, 181, 2), (1, 2), (1, 1, 16, 181, 32, 2)),
])
def test_continuous_segment_map_scratch_preserves_sparse_lossless_chunks(
    tmp_path, shape, index, chunks,
):
    frame_axis = len(index)
    values = np.arange(np.prod(shape[frame_axis:]), dtype=np.float32).reshape(shape[frame_axis:])
    values.flat[:5] = [np.nan, -0.0, np.inf, -np.inf, 0.0]
    options = segment_map_scratch_options(shape, frame_axis=frame_axis)

    with ProductStorage(directory=tmp_path) as storage:
        model = OutputModel(storage, tmp_path / "unused.h5")
        with model.build_arrays() as allocate:
            backing = allocate(shape, h5_options=options)
            backing[(*index, slice(None, 3))] = values[:3]
            backing[(*index, slice(3, None))] = values[3:]

        with h5py.File(backing.reference.path) as source:
            dataset = source["data"]
            assert dataset.chunks == chunks
            assert dataset.compression == "lzf" and dataset.shuffle
            assert dataset.id.get_num_chunks() == 2 * 6  # Two time tiles and six column tiles.

        read = storage.read(storage.store(backing))
        assert read[(*index, slice(12))].tobytes() == values[:12].tobytes()
        assert read[(*index, slice(None), slice(None), slice(3, 13))].tobytes() == values[:, :, 3:13].tobytes()
        assert np.isnan(read[(0,) * frame_axis]).all()


def test_continuous_segment_map_scratch_allows_empty_vessels(tmp_path):
    shape = (0, 8, 181, 181)
    with ProductStorage(directory=tmp_path) as storage:
        model = OutputModel(storage, tmp_path / "unused.h5")
        with model.build_arrays() as allocate:
            backing = allocate(shape, h5_options=segment_map_scratch_options(shape, frame_axis=1))
        assert backing[()].shape == shape


@pytest.mark.parametrize(("time_count", "checksums", "uses_parallel"), [
    (20, False, True),
    (19, False, False),
    (20, True, False),
])
def test_aligned_block_writes_standard_lossless_hdf5_chunks(
    tmp_path, monkeypatch, time_count, checksums, uses_parallel,
):
    monkeypatch.setattr("runtime_limits.cap_parallel_jobs", lambda _: 2)
    shape = (5, 7, time_count, 2, 3)
    chunks = (5, 7, 4, 1, 1)
    rng = np.random.default_rng(410)
    values = rng.uniform(-1, 1, (7, 5, time_count)).astype(np.float32).transpose(1, 0, 2)
    values[0, 0, :5] = [np.nan, -0.0, np.inf, -np.inf, 0.0]
    key = (slice(None), slice(None), slice(None), 1, 2)
    with ProductStorage(directory=tmp_path) as storage:
        model = OutputModel(storage, tmp_path / "published.h5")
        with model.build_arrays() as allocate:
            backing = allocate(shape, h5_options={"chunks": chunks, "fletcher32": checksums})
            backing.write_aligned_block(key, values)
        with model.checkpoint():
            model.create_dataset("maps", data=backing)
        model.publish()

        assert storage.metrics.snapshot().get("h5_parallel_gzip_writes", 0) == uses_parallel
        with h5py.File(model.filename) as output:
            dataset = output["maps"]
            assert dataset.chunks == chunks
            assert dataset.compression == "gzip" and dataset.shuffle
            assert dataset.fletcher32 == checksums
            assert dataset.id.get_num_chunks() == 5
            assert dataset[key].tobytes() == values.tobytes()
            assert np.isnan(dataset[..., 0, 0]).all()


def test_replacing_attribute_infers_dtype_again(tmp_path):
    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "output.h5")
        model.attrs.create("value", 1, dtype=np.uint8)
        model.attrs["value"] = 300
        model.publish()
        with h5py.File(model.filename) as output:
            assert output.attrs["value"] == 300


def test_managed_source_copy_does_not_filter_string_metadata(tmp_path):
    with h5py.File(tmp_path / "source.h5", "w") as source, ProductStorage() as storage:
        dataset = source.create_dataset(
            "labels", data=["artery", "vein"], dtype=h5py.string_dtype("utf-8")
        )
        dataset.attrs["description"] = "source labels"
        model = OutputModel(storage, tmp_path / "output.h5")
        _copy_source_object(dataset, model, "copied")
        assert not model.records["copied"].options
        model.publish()
        with h5py.File(model.filename) as output:
            assert output["copied"].asstr()[:].tolist() == ["artery", "vein"]
            assert output["copied"].attrs["description"] == "source labels"


def test_failed_destination_copy_keeps_previous_output_and_cleans_staging(tmp_path, monkeypatch):
    final = tmp_path / "output.h5"
    final.write_bytes(b"previous output")

    def fail_copy(source, destination):
        Path(destination).write_bytes(b"partial")
        raise OSError("destination unavailable")

    monkeypatch.setattr("input_output.writers.h5_publication.shutil.copyfile", fail_copy)
    with ProductStorage() as storage:
        model = OutputModel(storage, final)
        model.create_dataset("value", data=1)
        with pytest.raises(OSError, match="destination unavailable"):
            model.publish()
        assert final.read_bytes() == b"previous output"
        assert not list(tmp_path.glob(".ef-*.h5"))
        assert not list(storage.directory.glob("*.h5"))


def test_dataset_commits_are_immutable_while_groups_remain_shared_and_authorized(tmp_path):
    """Two producers share a namespace; rejected writes roll back only new work."""
    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "result.h5")
        with model.checkpoint(owner="A"):
            model.create_dataset("Temporary/value", data=1)
            del model["Temporary/value"]
            del model["Temporary"]
            data = model.create_dataset("Shared/Mean", data=[1, 2])
            data[0] = 3
            data.attrs["unit"] = "pixels"
            model.create_dataset("Shared/Mean", data=[3, 4])
            model["Shared/Mean"].attrs["unit"] = "pixels"
        records, cursor = model.committed_delta({})
        assert "Shared/Mean" in records
        assert not any(path.startswith("Temporary") for path in records)
        with model.checkpoint(owner="B"):
            model.create_dataset("Shared/Maximum", data=[9])
            model.require_group("Shared/Subgroup")
        records, cursor = model.committed_delta(cursor)
        assert "Shared/Maximum" in records and "Shared/Mean" not in records
        for owner, expected in (("A", OutputImmutableError), ("B", OutputOwnershipError)):
            for mutate in (
                lambda: model.create_dataset("Shared/Mean", data=[99]),
                lambda: model["Shared/Mean"].__setitem__(0, 99),
                lambda: model["Shared/Mean"].attrs.__setitem__("unit", "wrong"),
                lambda: model.__delitem__("Shared/Mean"),
            ):
                with pytest.raises(expected), model.checkpoint(owner=owner):
                    model.create_dataset("Rejected/value", data=99)
                    records, _ = model.committed_delta(cursor)
                    assert "Rejected/value" not in records
                    mutate()
                assert "Rejected" not in model
        with model.writing_as("B"):
            for mutate, expected in (
                (lambda: model.__delitem__("Shared"), OutputImmutableError),
                (lambda: model.create_dataset("Shared", data=1), OutputPathConflictError),
                (lambda: model.create_dataset("Shared/Mean/child", data=1), OutputPathConflictError),
                (lambda: model.require_group("Shared/Mean"), OutputPathConflictError),
                (lambda: model["Shared"].attrs.__setitem__("title", "unauthorized"), OutputOwnershipError),
                (lambda: model.attrs.__setitem__("pipeline_status", "unauthorized"), OutputOwnershipError),
            ):
                with pytest.raises(expected):
                    mutate()
        with model.checkpoint(owner="A"):
            model["Shared"].attrs["title"] = "authorized"
        np.testing.assert_array_equal(model["Shared/Mean"][:], [3, 4])
        np.testing.assert_array_equal(model["Shared/Maximum"][:], [9])
        assert model["Shared/Mean"].attrs["unit"] == "pixels"
        model.publish()
        with h5py.File(model.filename) as result:
            assert result["Shared"].attrs["title"] == "authorized"
            assert result["Shared/Mean"].attrs["unit"] == "pixels"


def _observe_committed_datasets(model):
    batches, cursor = [], {}

    def observed(current):
        records, next_cursor = current.committed_delta(cursor)
        datasets = {path: record for path, record in records.items() if record.kind == "dataset"}
        if datasets:
            batches.append(datasets)
        cursor.clear()
        cursor.update(next_cursor)

    model.bind_commit_listener(observed)
    return batches, observed


def test_commit_listener_hides_child_commits_until_outer_acceptance(tmp_path):
    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "output.h5")
        batches, _ = _observe_committed_datasets(model)
        with pytest.raises(RuntimeError, match="outer rejected"), model.checkpoint(owner="producer"):
            with model.checkpoint() as child:
                model.create_dataset("Rejected/value", data=[1, 2])
                child.commit(("Rejected/value",))
                assert model.records["Rejected/value"].committed
                assert not batches
            assert not batches
            raise RuntimeError("outer rejected")
        assert "Rejected" not in model and not batches
        with model.checkpoint(owner="producer"):
            model.create_dataset("Accepted/value", data=[3, 4])
            assert not batches
        assert [set(batch) for batch in batches] == [{"Accepted/value"}]


def test_nonexposed_handoff_notifies_before_producer_returns_and_survives_later_failure(tmp_path):
    from input_output.output_manager import OutputManager
    from input_output.runs.layout import HoloRunLayout
    from pipeline_engine.context import PipelineContext, managed_invocation
    from pipeline_engine.execution.invocation import _pipeline_checkpoint
    from pipeline_engine.stage_graph import StageGraph, StageSpec, ProductSpec
    from pipeline_engine.stage_graph.executor import StageGraphExecutor

    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "output.h5")
        manager = OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo"))
        batches, _ = _observe_committed_datasets(model)
        exposed = []
        context = PipelineContext(work_h5=model, holodoppler_h5=None, dopplerview_h5=None,
                                  output_manager=manager, pipeline_name="science", variables={},
                                  on_product_commit=lambda *args: exposed.append(args), settings=UserSettings(values={}))

        def produce(ctx):
            ctx.dag.handoff("value", np.array([7., -0., np.nan]))
            assert [set(batch) for batch in batches] == [{"Scientific/value"}]
            assert not exposed  # A non-exposed handoff has no acceptance callback.
            raise ValueError("later calculation failed")

        graph = StageGraph((StageSpec("produce", produce, products=(
            ProductSpec("value", "Scientific/value", {"unit": "Hz"}),
        )),))
        with pytest.raises(RuntimeError, match="later calculation failed"), managed_invocation(context):
            with _pipeline_checkpoint(model, context.state.raw, manager, owner="science") as outer:
                StageGraphExecutor(graph, context, outer.commit, _pipeline_checkpoint).run()
        assert [set(batch) for batch in batches] == [{"Scientific/value"}]
        assert model.records["Scientific/value"].committed
        assert batches[0]["Scientific/value"].attrs["unit"] == "Hz"
        np.testing.assert_array_equal(model["Scientific/value"][:], [7., -0., np.nan])


def test_commit_listener_late_binding_and_single_owner_do_not_repeat_dataset_deltas(tmp_path):
    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "output.h5")
        with model.checkpoint(owner="producer"):
            model.create_dataset("value", data=3)
        batches, callback = _observe_committed_datasets(model)
        assert [set(batch) for batch in batches] == [{"value"}]
        model.bind_commit_listener(callback)
        with model.checkpoint(owner="producer"):
            model.require_group("Empty")
        assert len(batches) == 1
        with pytest.raises(RuntimeError, match="already bound"):
            model.bind_commit_listener(lambda current: None)
        model.bind_commit_listener(None)
        with model.checkpoint(owner="producer"):
            model.create_dataset("later", data=4)
        assert len(batches) == 1


@pytest.mark.parametrize("failure", [OSError("writer is unavailable"), KeyboardInterrupt(), SystemExit(2)])
def test_commit_listener_failure_preserves_accepted_records_and_state(tmp_path, failure):
    from input_output.output_manager import OutputManager
    from input_output.runs.layout import HoloRunLayout
    from pipeline_engine.execution.invocation import _pipeline_checkpoint

    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "output.h5")
        attempts = []

        def failed(current):
            if "value" in current.committed_records():
                attempts.append(1)
                raise failure

        model.bind_commit_listener(failed)
        manager = OutputManager(HoloRunLayout.from_holo(tmp_path / "scan.holo"))
        state = {"before": 1}
        with _pipeline_checkpoint(model, state, manager, owner="producer"):
            model.create_dataset("value", data=7)
            state["accepted"] = 2
        assert model.commit_listener_error is failure
        assert model.records["value"].committed and state == {"before": 1, "accepted": 2}
        with model.checkpoint(owner="producer"):
            model.create_dataset("later", data=8)
        assert attempts == [1] and model.records["later"].committed


def test_standalone_publish_cannot_commit_records_owned_by_an_active_service(tmp_path):
    with ProductStorage() as storage:
        model = OutputModel(storage, tmp_path / "output.h5")
        batches, listener = _observe_committed_datasets(model)
        model.create_dataset("unfinished", data=1)
        with pytest.raises(RuntimeError, match="already bound"):
            model.publish()
        assert not model.records["unfinished"].committed and not batches
        # Cleanup from an unrelated/failed service must preserve the live owner.
        model.detach_commit_listener(lambda current: None)
        with model.checkpoint(owner="producer"):
            model.create_dataset("accepted", data=7)
        assert [set(batch) for batch in batches] == [{"accepted"}]
        model.detach_commit_listener(listener)
        with model.checkpoint(owner="producer"):
            model.create_dataset("later", data=8)
        assert len(batches) == 1
