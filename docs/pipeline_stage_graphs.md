# Pipeline-owned stage graphs

A pipeline can return a `StageGraph` containing `StageSpec` nodes. The pipeline
package owns calculations, `ProductSpec` declarations, packers, and exports;
`pipeline_engine/stage_graph/` validates and executes the graph. A simple
pipeline may still return its normal result directly.

## Products and dependencies

A stage publishes each declared product with `ctx.dag.handoff(name, value)`.
A `ProductSpec` can name one HDF5 path or use a packer that returns the usual
path-to-payload mapping. Handoffs snapshot values and atomically commit their
datasets. Duplicate handoffs and overlapping output paths are errors. Managed
graph stages must not bypass handoff for HDF5 writes.

| Declaration | Meaning |
|---|---|
| `InputUse` | Declares the HD or DV access pattern for input planning and prefetch |
| `requires` | Product must have been handed off |
| `optional_requires` | Wait for the producer, then read with `ctx.dag.get` if available |
| `after` | Named stage must finish successfully |
| `artifact_stages` | Wait for exports from named `pipeline/stage` pairs in the same variant. Declare those producer pipelines as whole-pipeline prerequisites. |
| `ProductSpec(optional=True)` | Producer may omit the product |
| `ProductSpec(exposed=True)` | Product may cross a pipeline/process boundary |
| `ctx.dag.skip(reason)` | Expected missing input, recorded without a failure |

The planner rejects missing producers, duplicate names, and cycles. Consumers
of an already committed product can continue after its producer later fails;
consumers of a missing required product skip. Independent stages continue.
Stage statuses, failures, skips, timings, and accepted product paths are
recorded in the result.

## Shared products

Look for an existing stage product before adding orchestration. Use
`requires` for a value the consumer needs and reserve `after` for a dependency
on stage completion alone. Source adapters validate HD and DV inputs when
they are opened or read.

Give each calculation shared across workflow variants one producer before
fan-out. Resolve any fallback common to all consumers in that producer and
hand off the result once. Use `optional_requires` when a consumer has useful
work it can do independently of an absent product. Declare prerequisite inputs
for every workflow selection that consumes the product.

In the velocity graph, `cardiac_timing` produces one set of beat boundaries
from Doppler moments. A band-ratio-only run can read moments for timing and
the shared outer background image. The selected workflows consume the timing
product and apply it to their own velocity signals. [Velocity core graph](../src/pipelines/velocity/runner.py)

## Artifacts, processes, and variants

`artifact=True` stages become eligible as soon as their declared products are
ready. Shared figure writers snapshot figures and render them through the
background artifact pool. A stage-level `wait_for_artifacts=True` joins exports
from that stage's ancestors. Output writers register artifact
ownership so rollback removes only files owned by the failing invocation.

To share a stage product with another pipeline, expose its `ProductSpec` and
declare a `ProductRequirement` in the consumer. A coordinator graph can start
with an unresolved product from another pipeline. Only stages that declare it
wait. When no stage can advance, the coordinator closes the active checkpoint
and runs other eligible invocations until a product or export arrives. Stage
callbacks run to completion on the owning thread. Each velocity workflow keeps
its own context, product store, status, HDF5 root, and artifact namespace.

See `src/pipeline_engine/stage_graph/`,
`src/pipeline_engine/product_exchange/`, and `test/test_pipeline_graphs.py` for
the current API and focused coverage.
