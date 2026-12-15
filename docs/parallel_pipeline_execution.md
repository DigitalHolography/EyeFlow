# Coordinator and process execution

`pipeline_engine.execution.runtime` owns the resolved run, shared input
service, output model, resource budget, accepted products, and final
publication. GUI and CLI enter through `execution.run_service`.

## Scheduling and inputs

Pipeline declarations may set `execution_mode="process"`; coordinator execution
is the default. Dependency-ready work can overlap across processes and the
coordinator. Process entry points must be importable registered pipelines.
Shared topology preparation can run in a worker alongside base velocity
estimation. Velocity analysis waits for both. After topology is ready,
spatial spectrogram reduction can run alongside velocity analysis. Beat-resolved
spectra use both the reduced spectra and velocity timing. Displacement
registration and its profile/map analysis also use workers. Variant producers
and descendants retain coordinator execution.
`pipeline_engine/execution/scheduler.py`, `worker.py`, `process_executor.py`,
and `protocol.py` own dispatch and bounded event queues.

The coordinator opens HD/DV sources and configures `pipeline_engine/io/input/`.
Replay-backed datasets are staged on demand in bounded reads to shared,
read-only `.npy` files. For direct reads from local storage, each worker opens
its own read-only HDF5 handle. `EYEFLOW_SCRATCH_DIR` may select a local scratch
directory. Network scratch is rejected, and exhaustion fails explicitly. Input
mappings and worker files remain alive until their consumers finish.

## Commits, failures, and resources

`OutputModel` holds HDF5 groups, attributes, and payload references before
final serialization. Managed checkpoints journal changed records only.
Stage handoffs commit their declared products atomically; later failures keep
accepted products and discard uncommitted changes. State checkpoints track
bindings, so committed mutable objects must not be edited in place. A worker
publishes closed local snapshots by acknowledged queue event; an abrupt exit
retains its last acknowledged snapshot. Unpublished work cannot be recovered.

A shared batch budget admits compute, input storage, retained arrays, and
rendering. Automatic GPU selection is probed once before any run output is
replaced; an unavailable automatic CuPy/CUDA backend pins the batch and spawned
workers to CPU. Explicit CuPy selection fails before execution. Resource
admission considers CPU availability and RAM reservations, with local spill
for large retained arrays. Admission estimates are not OS-enforced memory
limits. `resources.py` owns current thresholds; measure representative input
and scratch usage before tuning them.

The Moments report joins the branch, pulse, and blood-volume-rate figures it
reads. Per-segment cross-section images and BandRatio figures can finish
independently. A coordinator graph can park between stages while waiting for
an exposed product or artifact, leaving the coordinator free to run other
ready work. Acquisition completion joins all exports.
The coordinator writes the accepted HDF5 locally, copies to a destination-side
staging file, and renames it to the final path. Incomplete runs can publish
accepted products with failure status. Analysis of the next input may overlap
the preceding input's export and publication; batch return waits for all
started inputs.

For per-product dependencies and artifact ownership, see
[stage graphs](pipeline_stage_graphs.md). Tests for process spawn, input replay,
crash recovery, and final publication start in `test/test_parallel_coordinator.py`.
