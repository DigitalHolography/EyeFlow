"""Compatibility and immutable storage for run-local continuous gradients."""

from __future__ import annotations

from hashlib import blake2b

from input_output.readers.nodes import is_dataset
import numpy as np

from calculations.vessel_segments.measurement import SegmentMeasurementSettings
from calculations.vessel_segments.sampling.models import SegmentSamplingPlan


def continuous_gradient_key(moment0ff, masks, topologies, settings, filter_settings):
    """Identify read-only HD data and all spatial inputs, excluding beat timing.

    Dataset identity is scoped to the open input file. Fingerprint spatial arrays
    so equivalent plans can share results and changed masks/rotations cannot.
    Unsupported direct-call inputs bypass sharing rather than guess identity.
    """
    if not is_dataset(moment0ff) or not all(
        isinstance(plan, SegmentSamplingPlan) for plan in topologies.values()
    ):
        return None
    plans = []
    for name in ("artery", "vein"):
        plan = topologies[name]
        native = plan.native
        plans.append((
            name,
            native.ring_settings,
            native.optic_disc_center_xy,
            _mask_fingerprint(masks[name]),
            plan.spatial_fingerprint(),
        ))
    return (
        "spatial_gradient_moment0.continuous",
        moment0ff.id, tuple(moment0ff.shape), moment0ff.dtype.str,
        tuple(plans), SegmentMeasurementSettings.from_value(settings), filter_settings,
    )


def freeze_continuous_gradients(segments, *, storage=None):
    """Protect cached measurement arrays from downstream in-place changes."""
    if storage is not None:
        from data_manager import DataManager

        data = DataManager(storage)
        return data.read(data.accept(segments))
    for result in segments:
        result.segment_signal.setflags(write=False)
        for pair in (result.transverse, result.longitudinal, result.mean_images):
            if pair is not None:
                pair.unmasked.setflags(write=False)
                pair.masked.setflags(write=False)
    return segments


def _mask_fingerprint(mask):
    values = np.ascontiguousarray(mask)
    return values.shape, values.dtype.str, blake2b(values.view(np.uint8), digest_size=32).digest()
