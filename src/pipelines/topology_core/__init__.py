"""Hidden shared retinal topology preparation pipeline."""

from pipeline_engine import PipelineContext, StageGraph, pipeline

from .runner import run_topology_core, topology_graph


@pipeline(
    name="topology_core",
    description=(
        "Prepare canonical retinal vessel topology and capillary analysis zones."
    ),
    requires=["numpy", "h5py", "scipy", "skimage"],
    dag_produces=["prepared_topology", "capillary_analysis_zones"],
    graph_factory=topology_graph,
    input_slot="both",
    execution_mode="process",
    visibility="hidden",
)
def run(ctx: PipelineContext) -> StageGraph:
    return run_topology_core(ctx)


__all__ = ["run"]
