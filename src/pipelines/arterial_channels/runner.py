"""Use the existing cardiac detector only for timing. Measure native powers afresh."""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np

from calculations.arterial_channels import compute_vessel_channels
from calculations.topology.arterial_masks import build_vessel_masks
from calculations.topology.morphology import DEFAULT_BACKGROUND_MASK_RADIUS_PX, dilate_background_mask
from input_output.schema.eyeflow_output import VELOCITY_WORKFLOW_FOLDERS
from pipeline_engine import InputAccess, InputUse, PipelineContext, ProductSpec, StageGraph, StageSpec
from pipelines.topology_core.runner import prepared_topologies
from pipelines.velocity import velocity_workflows
from utils.logger import Logger

from .outputs import pack_vessel_channels


def _measure(ctx: PipelineContext) -> None:
    ctx.require_inputs("hd", "dv")
    hd = ctx.inputs.hd.as_holodoppler()
    powers = hd.arterial_powers()
    workflows = velocity_workflows(ctx)
    timing = workflows.moments or workflows.bandratio
    if timing is None or timing.cardiac_cycle_source != "artery":
        raise ValueError("Beat-resolved channels require at least two detected arterial upstrokes.")
    if not np.isclose(timing.dt_seconds, powers.frame_interval_s):
        raise ValueError("Arterial phase timing disagrees with the HD frame interval.")
    if timing.cardiac_cycle.systole.signal_filtered.shape != (powers.moment0.shape[0],):
        raise ValueError("Arterial pulse timing and study videos have different frame counts.")
    boundaries = timing.cycle_boundary_indexes
    gaps = timing.cardiac_cycle.systole.suspected_missed_beat_gaps
    missed = np.isin(boundaries[:-1], [gap.start_index for gap in gaps])

    plans = prepared_topologies(ctx)
    shape = powers.moment0.shape[1:]
    segmentation, _, _ = ctx.inputs.dv.as_dopplerview().calibrated_segmentation(hd, shape)
    vessels = segmentation.vessels
    native = {"artery": vessels.artery, "vein": vessels.vein}
    masks = {}
    for vessel, mask in native.items():
        plan = plans[vessel]
        if vessel == "vein" and segmentation.optic_disc.is_fallback:
            Logger.log_warning("Skipping venous channels because the optic disc is unavailable.")
            continue
        support = build_vessel_masks(plan.native, mask, plan.rotation_degrees)
        if not any(indices.size for indices in support.rv.flat):
            if vessel == "artery":
                raise ValueError("The arterial topology has no sampled lumen segments.")
            Logger.log_warning("Skipping venous channels because no vein segments were sampled.")
            continue
        masks[vessel] = support

    # Always exclude both vessel classes, including veins disabled by disc fallback.
    background = dilate_background_mask(
        vessels.artery | vessels.vein, DEFAULT_BACKGROUND_MASK_RADIUS_PX,
    )
    signals = compute_vessel_channels(
        *powers.videos, masks=masks, vessel_masks=native, background_mask=background,
        cycle_boundaries=boundaries, dt_seconds=powers.frame_interval_s,
    )
    channels = {}
    wall_support = {}
    for vessel, measurements in signals.items():
        # Keep the same missed intervals in both vessels without inventing beats.
        for values in measurements.per_beat.values():
            values[:, missed] = np.nan
        channels.update(pack_vessel_channels(
            measurements, masks[vessel], powers, boundaries, missed,
            plans[vessel].native.branch_ids, vessel=vessel,
        ))
        wall_support[vessel] = native[vessel], masks[vessel].sampled_wall_mask
    ctx.dag.handoff("channels", channels)
    ctx.dag.handoff("wall_support", wall_support)


def _wall_figures(ctx: PipelineContext) -> None:
    """Use the same background and green highlights as the outer neighborhoods."""
    if not ctx.output.available:
        return
    from input_output.writers.png import FigureArtifactWriter
    from pipelines.velocity_analysis.artifacts.figures.common import display_frequency, display_velocity
    from pipelines.velocity_analysis.artifacts.figures.plotting import (
        _mask_background_map, _matlab_vessel_colormap, _velocity_gradient_values,
    )
    from pipelines.velocity_analysis.runner import _moment0ff_background

    support = ctx.dag.require("wall_support")
    for vessel, (_, inner) in support.items():
        ctx.output.write_png(inner, f"masks/sampled_inner_neighborhood_{vessel}.png")
    background = _moment0ff_background(ctx, support["artery"][0].shape)
    workflows = velocity_workflows(ctx)
    for method, result in (("doppler_moments", workflows.moments), ("frequency_bands", workflows.bandratio)):
        if result is None:
            continue
        workflow = VELOCITY_WORKFLOW_FOLDERS[method]
        maps = result.maps
        base = display_frequency(maps.frms_average) if background is None else background
        values = _velocity_gradient_values(display_velocity(maps.velocity_average_masked), maps.section_mask)
        for vessel, (mask, inner) in support.items():
            manager = ctx.output.manager.for_artifact_namespace(workflow, suffix=f"{workflow}_{vessel}")
            _mask_background_map(
                FigureArtifactWriter(manager), base, mask, "seg_map_bkg_inner_neighborhood.png",
                cmap=_matlab_vessel_colormap(vessel), values=values,
                borderless=True, neighborhood=inner,
            )


def arterial_channels_graph(*, options: Iterable[str] = ()) -> StageGraph:
    return StageGraph((StageSpec(
        "measure", _measure,
        inputs=(
            InputUse("hd.metadata", InputAccess.SMALL),
            InputUse("hd.arterial_powers", InputAccess.SEQUENTIAL),
            InputUse("dv.vessels", InputAccess.SMALL),
            InputUse("dv.optional_segmentation", InputAccess.SMALL, optional=True),
        ),
        products=(ProductSpec("channels", pack=lambda values, ctx: values), ProductSpec("wall_support")),
    ), StageSpec(
        "wall_figures", _wall_figures, requires=("wall_support",), artifact=True,
        inputs=(InputUse("hd.moment0ff", InputAccess.SEQUENTIAL, optional=True),),
    )))
