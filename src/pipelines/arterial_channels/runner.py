"""Use the existing cardiac detector only for timing. Measure native powers afresh."""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np

from calculations.arterial_channels import compute_arterial_channels
from calculations.topology.arterial_masks import build_arterial_masks
from calculations.topology.morphology import DEFAULT_BACKGROUND_MASK_RADIUS_PX, dilate_background_mask
from pipeline_engine import InputAccess, InputUse, PipelineContext, ProductSpec, StageGraph, StageSpec
from pipelines.topology_core.runner import prepared_topologies
from pipelines.velocity import velocity_workflows

from .outputs import pack_arterial_channels


def _measure(ctx: PipelineContext) -> None:
    ctx.require_inputs("hd", "dv")
    hd = ctx.inputs.hd.as_holodoppler()
    powers = hd.arterial_powers()
    workflows = velocity_workflows(ctx)
    timing = workflows.moments or workflows.bandratio
    if timing is None or timing.cardiac_cycle_source != "artery":
        raise ValueError("Arterial channels require at least two detected arterial upstrokes.")
    if not np.isclose(timing.dt_seconds, powers.frame_interval_s):
        raise ValueError("Arterial phase timing disagrees with the HD frame interval.")
    if timing.cardiac_cycle.systole.signal_filtered.shape != (powers.moment0.shape[0],):
        raise ValueError("Arterial pulse timing and study videos have different frame counts.")
    boundaries = timing.cycle_boundary_indexes
    gaps = timing.cardiac_cycle.systole.suspected_missed_beat_gaps
    missed = np.isin(boundaries[:-1], [gap.start_index for gap in gaps])

    plan = prepared_topologies(ctx)["artery"]
    shape = powers.moment0.shape[1:]
    segmentation, _, _ = ctx.inputs.dv.as_dopplerview().calibrated_segmentation(hd, shape)
    vessels = segmentation.vessels
    masks = build_arterial_masks(plan.native, vessels.artery, plan.rotation_degrees)
    if not any(indices.size for indices in masks.rv.flat):
        raise ValueError("The arterial topology has no sampled lumen segments.")
    # Keep both vessel classes out of the surrounding power estimates, even
    # when the vein measurement itself was disabled by the optic-disc fallback.
    background = dilate_background_mask(vessels.artery | vessels.vein,
                                        DEFAULT_BACKGROUND_MASK_RADIUS_PX)
    signals = compute_arterial_channels(
        *powers.videos, rv_mask=masks.rv, i_mask=masks.wall, i_weights=masks.wall_weights,
        artery_mask=vessels.artery, background_mask=background,
        cycle_boundaries=boundaries, dt_seconds=powers.frame_interval_s,
    )
    # A suspected missed onset cannot safely be treated as one long heartbeat.
    # Preserve the measured interval and position for review without inventing beats.
    for values in signals.per_beat.values():
        values[:, missed] = np.nan
    ctx.dag.handoff("channels", pack_arterial_channels(
        signals, masks, powers, boundaries, missed, plan.native.branch_ids,
        artery_mask=vessels.artery,
    ))


def arterial_channels_graph(*, options: Iterable[str] = ()) -> StageGraph:
    return StageGraph((StageSpec(
        "measure", _measure,
        inputs=(
            InputUse("hd.metadata", InputAccess.SMALL),
            InputUse("hd.arterial_powers", InputAccess.SEQUENTIAL),
            InputUse("dv.vessels", InputAccess.SMALL),
            InputUse("dv.optional_segmentation", InputAccess.SMALL, optional=True),
        ),
        products=(ProductSpec("channels", pack=lambda values, ctx: values),),
    ),))
