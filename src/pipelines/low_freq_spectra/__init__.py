"""Selectable, once-per-run low-frequency spectral analysis."""

from pipeline_engine import PipelineContext, StageGraph, pipeline
from pipeline_engine.context import require_managed_runtime
from pipeline_engine.product_exchange import ProductRequirement
from pipelines.topology_core.runner import CAPILLARY_ANALYSIS_ZONES_STATE

from .runner import run_low_freq_spectra, spectral_graph, spatial_spectra_graph


@pipeline(
    name="spatial_spectra",
    description="Reduce HD spectra spatially using the shared capillary zones.",
    requires=["numpy", "h5py"],
    dag_requires=["capillary_analysis_zones"],
    input_slot="hd",
    visibility="hidden",
    run_once=True,
    execution_mode="process",
    process_state_keys=(CAPILLARY_ANALYSIS_ZONES_STATE,),
    graph_factory=spatial_spectra_graph,
)
def run_spatial_spectra(ctx: PipelineContext) -> StageGraph:
    require_managed_runtime(ctx, "spatial_spectra")
    return spatial_spectra_graph()


@pipeline(
    name="low_freq_spectra",
    description="Compute spatial, gap, and beat-resolved spectra from optional HD spectra.",
    requires=["numpy", "h5py", "scipy", "matplotlib"],
    dag_requires=["velocity_workflows"],
    product_requires=[ProductRequirement(alias="spatial", producer_pipeline="spatial_spectra", product="spatial")],
    dag_produces=["gap_spectrograms", "gap_per_beat_spectrograms"],
    input_slot="hd",
    run_once=True,
    graph_factory=spectral_graph,
)
def run(ctx: PipelineContext) -> StageGraph:
    return run_low_freq_spectra(ctx)
