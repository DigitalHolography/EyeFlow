"""Beat-resolved spectral widths and power ratios for arteries and veins."""

from pipeline_engine import PipelineContext, StageGraph, pipeline
from pipeline_engine.context import require_managed_runtime

from .runner import arterial_channels_graph


@pipeline(
    name="arterial_channels",
    description="Export continuous and beat-resolved spectral widths and ratios for arteries and veins.",
    requires=["numpy", "h5py", "scipy", "skimage", "cv2", "matplotlib", "PIL"],
    dag_requires=["prepared_topology", "velocity_workflows"],
    input_slot="both",
    run_once=True,
    graph_factory=arterial_channels_graph,
)
def run(ctx: PipelineContext) -> StageGraph:
    require_managed_runtime(ctx, "arterial_channels")
    return arterial_channels_graph()
