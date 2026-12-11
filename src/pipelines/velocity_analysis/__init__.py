"""Selectable velocity analysis products."""

from pipeline_engine import PipelineContext, PipelineOption, StageGraph, pipeline
from pipeline_engine.product_exchange import ProductRequirement

from .runner import velocity_analysis
from .models import VelocityAnalysis
from .runner import run_velocity_analysis, velocity_analysis_graph


@pipeline(
    name="velocity_analysis",
    description=(
        "Analyze continuous and per-beat velocity with optional spatial products."
    ),
    requires=["numpy", "h5py", "scipy", "skimage", "matplotlib", "PIL"],
    dag_requires=["velocity", "prepared_topology"],
    product_requires=[ProductRequirement(alias="vessel_neighborhoods", producer_pipeline="topology_core",
                                         product="vessel_neighborhoods")],
    dag_produces=["velocity_analysis"],
    options=[
        PipelineOption(
            "velocity_flow_gifs",
            "Velocity flow GIFs",
            "Synchronized velocity map, artery and vein histograms, and combined animation.",
            default_enabled=False,
        ),
        PipelineOption(
            "segments",
            "Segments",
            "Continuous and per-beat velocity signals for spatial vessel segments.",
        ),
        PipelineOption(
            "segment_velocity_maps",
            "Segment velocity maps",
            (
                "Per-beat segment velocity-map datasets and first-beat "
                "artery/vein mosaic movies."
            ),
            default_enabled=False,
            requires=("segments",),
        ),
        PipelineOption(
            "velocity_profiles",
            "Velocity profiles",
            "Per-beat cross-section velocity profiles.",
            default_enabled=False,
            requires=("segments",),
        ),
        PipelineOption(
            "velocity_profile_analysis",
            "Velocity profile analysis",
            "Weighted quadratic fits of artery and vein transverse profiles.",
            default_enabled=False,
            requires=("velocity_profiles",),
        ),
        PipelineOption(
            "velocity_profile_fft",
            "Velocity profile FFT",
            "Per-beat temporal FFTs of cross-section velocity profiles.",
            default_enabled=False,
            requires=("velocity_profiles",),
        ),
        PipelineOption(
            "quadrants",
            "Quadrants",
            "Four-quadrant velocity and per-beat velocity aggregates.",
            requires=("segments",),
        ),
    ],
    graph_factory=velocity_analysis_graph,
    input_slot="both",
)
def run(ctx: PipelineContext) -> StageGraph:
    return run_velocity_analysis(ctx)


__all__ = ["VelocityAnalysis", "run", "velocity_analysis"]
