"""Selectable, shared input to six-channel arterial reconstruction."""

from pipeline_engine import PipelineContext, StageGraph, pipeline
from pipeline_engine.context import require_managed_runtime

from .runner import arterial_channels_graph


@pipeline(
    name="arterial_channels",
    description="Export six unsmoothed arterial moment and band-ratio channels by beat and segment.",
    requires=["numpy", "h5py", "scipy", "skimage", "cv2", "matplotlib", "PIL"],
    dag_requires=["prepared_topology", "velocity_workflows"],
    input_slot="both",
    run_once=True,
    graph_factory=arterial_channels_graph,
)
def run(ctx: PipelineContext) -> StageGraph:
    require_managed_runtime(ctx, "arterial_channels")
    return arterial_channels_graph()
