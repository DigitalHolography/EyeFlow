"""Orchestrate velocity estimation and shared Doppler moments beat timing."""

from __future__ import annotations

from collections.abc import Iterable
from copy import copy
from dataclasses import replace

import numpy as np

from calculations.blood_flow_velocity.signal_analysis.cardiac_cycle import (
    CardiacCycleAnalysis,
    cardiac_cycles_from_available_vessel,
    missing_vessel_cardiac_cycles,
    spectral_cardiac_cycle_analysis,
)
from data_manager import InvocationResource
from input_output.schema.eyeflow_output import (
    VELOCITY_WORKFLOW_FOLDERS,
    VELOCITY_WORKFLOW_ROOTS,
    processing_path,
)
from input_output.schema.provenance import vessel_size_correction_label
from input_output.writers.h5_output import PipelineH5Output
from pipeline_engine import ExecutionVariant, PipelineContext, ProductSpec, StageGraph, StageSpec
from pipeline_engine.stage_graph import InputAccess, InputUse
from pipeline_engine.context import require_managed_runtime
from pipelines.vessel_inputs import load_vessel_topology_inputs
from utils.logger import Logger
from velocity_calibration import physical_velocity_provenance

from .estimation import estimate_retinal_velocity
from .models import RetinalVelocity, RetinalVelocityData, VelocityWorkflows
from .outputs import pack_velocity_outputs, pack_vessel_background_outputs
from .signal_processing import build_velocity, DEFAULT_VELOCITY_SIGNAL_LOWPASS_HZ

VELOCITY_STATE = "velocity"
VELOCITY_WORKFLOWS_STATE = "velocity_workflows"


def _inputs(ctx):
    Logger.log("Starting velocity core processing...")
    sources = {}
    failures = {}
    methods = ctx.velocity_workflows
    for method in dict.fromkeys((*methods, *VELOCITY_WORKFLOW_ROOTS)):
        method_ctx = copy(ctx)
        method_ctx.velocity_estimation_method = method
        try:
            sources[method] = load_vessel_topology_inputs(method_ctx)
        except Exception as exc:  # noqa: BLE001 - isolate a failed scientific workflow
            failures[method] = str(exc)
            if method in methods or method == "doppler_moments":
                Logger.log_warning(f"Skipping {method}: {exc}")
            else:
                Logger.log_debug(f"Shared background for {method} unavailable: {exc}")

    reference = next((sources[method] for method in methods if method in sources), None)
    if reference is None:
        raise RuntimeError(f"No selected velocity workflow has usable inputs: {failures}")
    vessels = reference.segmentation.vessels
    native_vein = vessels.velocity_background_vein
    if native_vein is None:
        native_vein = vessels.vein
    for name, mask in (("artery", vessels.artery), ("vein", native_vein)):
        if not np.any(mask):
            Logger.log_warning(
                f"DopplerView {name} mask is empty. Velocity measurements for this vessel are unavailable."
            )
    ctx.dag.handoff("inputs", (
        {method: InvocationResource(source) for method, source in sources.items()},
        failures, _source_shape(reference),
    ))


def _estimates(ctx):
    sources, initial_failures, reference_shape = ctx.dag.require("inputs")
    failures = dict(initial_failures)
    estimates = {}
    for method, source in sources.items():
        try:
            if _source_shape(source) != reference_shape:
                raise ValueError("Both workflows must share (frame, y, x) dimensions.")

            segmentation = source.segmentation
            vessels = segmentation.vessels
            retain_video = (
                method in ctx.velocity_workflows and ctx.pipeline_scheduled("velocity_analysis")
            )
            scratch = ctx.runtime.scratch
            allocator = scratch.empty_float32 if retain_video and scratch is not None else None
            estimates[method] = estimate_retinal_velocity(
                image_maps=source.image_maps,
                velocity_estimation_method=method,
                artery_mask=vessels.artery,
                vein_mask=vessels.vein,
                background_mask=vessels.velocity_background,
                optic_disc_center=segmentation.optic_disc.center,
                retain_velocity_video=retain_video,
                velocity_video_allocator=allocator,
            )
        except Exception as exc:  # noqa: BLE001 - isolate a failed scientific workflow
            failures[method] = str(exc)
            Logger.log_warning(f"Skipping {method}: {exc}")
    ctx.dag.handoff("estimates", (estimates, failures))


def _cardiac_timing(ctx):
    sources, _, reference_shape = ctx.dag.require("inputs")
    estimates, _ = ctx.dag.require("estimates")
    dt_seconds = next(iter(sources.values())).timing.dt_seconds
    moments = estimates.get("doppler_moments")
    if moments is None:
        analysis, vessel = missing_vessel_cardiac_cycles(reference_shape[0], dt_seconds), "none"
    else:
        analysis, vessel = detect_velocity_cardiac_cycles(moments, dt_seconds=dt_seconds)
    _log_cardiac_cycle_warnings(analysis, vessel, dt_seconds=dt_seconds)
    ctx.dag.handoff("cardiac_timing", (analysis, vessel, dt_seconds))


def _cycles(ctx: PipelineContext) -> None:
    sources, _, _ = ctx.dag.require("inputs")
    estimates, initial_failures = ctx.dag.require("estimates")
    cycle_analysis, cycle_source, dt_seconds = ctx.dag.require("cardiac_timing")
    failures = {
        method: error for method, error in initial_failures.items()
        if method in ctx.velocity_workflows
    }
    correction_label = vessel_size_correction_label(ctx.settings.bvr_vessel_size_correction)
    variants = []
    for method in ctx.velocity_workflows:
        velocity_data = estimates.get(method)
        if velocity_data is None:
            continue
        source = sources[method]
        try:
            provenance = {
                **physical_velocity_provenance(
                    velocity_estimation_method=method,
                ),
                **velocity_data.provenance,
                "cardiac_cycle_detection_method": "doppler_moments",
                "cardiac_cycle_detection_quantity": "physical_velocity",
                "cardiac_cycle_detection_unit": "mm/s",
                "cardiac_cycle_detection_source": cycle_source,
            }
            result = build_velocity(
                replace(velocity_data, provenance=provenance),
                cycle_analysis,
                cycle_source,
                dt_seconds=dt_seconds,
            )
            if method == "frequency_bands" and cycle_source != "none":
                # Use the shared systoles to guide the band's own velocity spectrum.
                spectral = spectral_cardiac_cycle_analysis(
                    result.continuous(cycle_source), dt_seconds, result.cycle_boundary_indexes.size,
                )
                result = replace(result, cardiac_cycle=replace(cycle_analysis, spectral=spectral))
            workflow_attrs = {**provenance, "vessel_size_correction": correction_label}
            try:
                pixel_pitch_m = source.pixel_pitch.isotropic_m
            except ValueError:
                # Velocity can be estimated without a scalar retinal pixel pitch.
                pass
            else:
                workflow_attrs.update(
                    pixel_pitch_source=source.pixel_pitch.source,
                    pixel_pitch_m=np.float32(pixel_pitch_m),
                )
            root = VELOCITY_WORKFLOW_ROOTS[method]
            variants.append(
                ExecutionVariant(
                    name=method,
                    state={VELOCITY_STATE: result, "velocity_source": InvocationResource(source)},
                    output_namespace=root,
                    artifact_namespace=VELOCITY_WORKFLOW_FOLDERS[method],
                    provenance=workflow_attrs,
                    artifact_suffix=VELOCITY_WORKFLOW_FOLDERS[method],
                )
            )
        except Exception as exc:
            failures[method] = str(exc)
            Logger.log_warning(f"Skipping {method}: {exc}")
    ctx.dag.handoff("workflows", (variants, failures))


def _publish(ctx):
    candidates, initial_failures = ctx.dag.require("workflows")
    sources, _, _ = ctx.dag.require("inputs")
    estimates, _ = ctx.dag.require("estimates")
    failures, variants = dict(initial_failures), []
    for variant in candidates:
        variant = replace(variant, state=dict(variant.state))
        try:
            packed = pack_velocity_outputs(variant.state[VELOCITY_STATE])
            qualified = {processing_path(path, variant.output_namespace): value for path, value in packed.items()}
            if variant.name == "frequency_bands":
                qualified.update(pack_vessel_background_outputs(
                    estimates[variant.name],
                    sources[variant.name].segmentation.vessels,
                    bandratio_outer=True,
                ))
            output = PipelineH5Output(ctx.runtime.work_h5, processing_root=variant.output_namespace,
                                      provenance=variant.provenance)
            output.set_attrs(variant.provenance)
            ctx.dag.handoff(variant.name + "_outputs", qualified)
        except Exception as exc:
            failures[variant.name] = str(exc)
            Logger.log_warning(f"Skipping {variant.name}: {exc}")
        else:
            variants.append(variant)
    if not variants:
        raise RuntimeError(f"No selected velocity workflow completed: {failures}")
    background_outputs = {}
    # The shared export used to include the BandRatio Inner_bkg maps.
    # for method, estimate in estimates.items():
    #     background_outputs.update(
    #         pack_vessel_background_outputs(estimate, sources[method].segmentation.vessels)
    #     )
    moments = estimates.get("doppler_moments")
    if moments is not None:
        background_outputs = pack_vessel_background_outputs(
            moments, sources["doppler_moments"].segmentation.vessels,
        )
    ctx.dag.handoff("background_outputs", background_outputs)
    results = {variant.name: variant.state[VELOCITY_STATE] for variant in variants}
    ctx.state.set(VELOCITY_WORKFLOWS_STATE, VelocityWorkflows(
        moments=results.get("doppler_moments"),
        bandratio=results.get("frequency_bands"),
    ))
    ctx.publish_execution_variants(variants, failures=failures)
    canonical = variants[0]
    for key, value in canonical.state.items():
        ctx.state.set(key, value)


def velocity_graph(*, options: Iterable[str] = ()) -> StageGraph:
    return StageGraph((
        StageSpec("inputs", _inputs, products=(ProductSpec("inputs"),), inputs=(
            InputUse("hd.metadata", InputAccess.SMALL),
            InputUse("dv.vessels", InputAccess.SMALL),
            InputUse("dv.optional_segmentation", InputAccess.SMALL, optional=True),
        )),
        StageSpec("estimates", _estimates, requires=("inputs",), products=(ProductSpec("estimates"),), inputs=(
            InputUse("hd.moment0", InputAccess.SEQUENTIAL, when="doppler_moments"),
            InputUse("hd.moment2", InputAccess.SEQUENTIAL, when="doppler_moments"),
            InputUse("hd.moment0", InputAccess.SEQUENTIAL, optional=True, when="frequency_bands"),
            InputUse("hd.moment2", InputAccess.SEQUENTIAL, optional=True, when="frequency_bands"),
            InputUse("hd.band_low", InputAccess.SEQUENTIAL, when="frequency_bands"),
            InputUse("hd.band_high", InputAccess.SEQUENTIAL, when="frequency_bands"),
            InputUse("hd.band_low", InputAccess.SEQUENTIAL, optional=True, when="doppler_moments"),
            InputUse("hd.band_high", InputAccess.SEQUENTIAL, optional=True, when="doppler_moments"),
        )),
        StageSpec("cardiac_timing", _cardiac_timing, requires=("inputs", "estimates"),
                  products=(ProductSpec("cardiac_timing"),)),
        StageSpec("cardiac_cycles", _cycles, requires=("inputs", "estimates", "cardiac_timing"),
                  products=(ProductSpec("workflows"),)),
        StageSpec("publish", _publish, requires=("inputs", "estimates", "workflows"), products=(
            ProductSpec("background_outputs", pack=lambda value, ctx: value),
            *(ProductSpec(method + "_outputs", pack=lambda value, ctx: value, optional=True)
              for method in VELOCITY_WORKFLOW_ROOTS),
        )),
    ))


def run_velocity(ctx: PipelineContext) -> StageGraph:
    require_managed_runtime(ctx, "velocity")
    return velocity_graph(options=ctx.options_for("velocity"))


def _source_shape(source):
    images = source.image_maps
    reference = (
        images.moment0 if source.velocity_estimation_method == "doppler_moments" else images.band_lf
    )
    return tuple(reference.shape)


def velocity(ctx) -> RetinalVelocity:
    """Return the canonical result produced by the DAG dependency."""

    value = ctx.state.get(VELOCITY_STATE)
    if not isinstance(value, RetinalVelocity):
        raise RuntimeError("Velocity state is unavailable; check the pipeline DAG dependency.")
    return value


def velocity_workflows(ctx) -> VelocityWorkflows:
    """Return successful workflow results without selecting a canonical method."""
    value = ctx.state.get(VELOCITY_WORKFLOWS_STATE)
    if value is None:
        raise RuntimeError("Velocity workflow state is unavailable; check the pipeline DAG dependency.")
    if not isinstance(value, VelocityWorkflows):
        raise TypeError("Velocity workflow state must be a VelocityWorkflows result.")
    return value


def cardiac_cycle_indexes(ctx) -> np.ndarray:
    """Return canonical zero-based frame indexes delimiting cardiac cycles."""

    return velocity(ctx).cycle_boundary_indexes


def _log_cardiac_cycle_warnings(
    analysis: CardiacCycleAnalysis,
    source: str,
    *,
    dt_seconds: float,
) -> None:
    """Record retained gaps that look like two or three cardiac periods."""

    if source == "none":
        Logger.log_warning(
            "Doppler moments did not provide a usable systole sequence in the artery or vein. "
            "The full recording is retained as one fallback cardiac cycle."
        )
        return

    for gap in getattr(analysis.systole, "suspected_missed_beat_gaps", ()):
        Logger.log_warning(
            "Possible missed systole in the Doppler moments "
            f"{source} signal: frames {gap.start_index} to {gap.stop_index} "
            f"span {gap.estimated_multiple}x the estimated cardiac period "
            f"({gap.interval_samples * dt_seconds:.3f}s versus "
            f"{gap.estimated_period_samples * dt_seconds:.3f}s). "
            "The interval was retained for per-beat analysis."
        )


__all__ = [
    "VELOCITY_STATE",
    "cardiac_cycle_indexes",
    "cardiac_cycles",
    "run_velocity",
    "velocity",
]


def detect_velocity_cardiac_cycles(
    velocity_data: RetinalVelocityData,
    *,
    dt_seconds: float,
) -> tuple[CardiacCycleAnalysis, str]:
    """Detect cycles from signed, background-corrected velocity in mm/s.

    The detector owns low-pass filtering; pass the estimator's unfiltered
    whole-vessel signals to avoid filtering them twice.
    """
    return cardiac_cycles_from_available_vessel(
        velocity_data.artery.velocity,
        velocity_data.vein.velocity,
        dt_seconds=float(dt_seconds),
        lowpass_freq_hz=DEFAULT_VELOCITY_SIGNAL_LOWPASS_HZ,
    )
