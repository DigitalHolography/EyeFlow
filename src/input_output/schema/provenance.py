"""Read the retained processing summary and dataset attributes."""

from __future__ import annotations

import h5py
from input_output.readers.nodes import is_group

from .eyeflow_output import CHANNEL_VARIANTS, EyeFlowOutputPaths, VELOCITY_WORKFLOW_ROOTS


# Spectral measurements share the velocity hierarchy but have their own units
# and HD sources. Keep the calibration of sibling ArterySignal/VeinSignal datasets.
_SPECTRAL_CHANNEL_ROOTS = tuple(
    "/" + EyeFlowOutputPaths.vessel_channels_root(
        method, vessel, period=period, scope=scope, signal=signal, band_limited=limited,
    ) + "/"
    for method in VELOCITY_WORKFLOW_ROOTS for vessel in ("artery", "vein")
    for scope in ("Global", "Segments") for period, signal, limited in CHANNEL_VARIANTS
)
INHERITED_PROVENANCE_KEYS_ATTR = "inherited_provenance_keys"
PROCESSING_SUMMARY_KEYS = frozenset({
    "velocity_estimation_method", "velocity_inpainting_radius", "velocity_unit",
    "velocity_background_mask_operation", "velocity_background_mask_radius_px",
    "velocity_inpainting_working_peak",
    "velocity_conversion_mode", "velocity_conversion_coefficient", "velocity_conversion_formula",
})
PROCESSING_GROUP_ONLY_KEYS = frozenset({
    "pixel_pitch_m", "pixel_pitch_source", "vessel_size_correction",
})
_WORKFLOW_SUMMARY_KEYS = {
    "ProcessingMoments": frozenset({"moment0_source_path", "moment2_source_path"}),
    "ProcessingBandRatio": frozenset({
        "band_lf_source_path", "band_hf_source_path", "velocity_background_mask_dilation_radius_px",
    }),
}


def processing_summary_keys(root: str) -> frozenset[str]:
    """Include the sources and parameters specific to each workflow."""
    return PROCESSING_SUMMARY_KEYS | _WORKFLOW_SUMMARY_KEYS.get(root.strip("/"), frozenset())


def vessel_size_correction_label(enabled: bool) -> str:
    """Return the serialized blood-volume-rate vessel-size correction method."""
    return "sqrt_diameter_over_0.08_mm" if enabled else "disabled"


def inherited_provenance(h5obj: h5py.Group | h5py.Dataset) -> dict[str, object]:
    """Read retained processing summaries, with nearest groups winning.

    Other group attributes (units, dimensions, metric definitions, etc.) do not
    implicitly apply to children. File-root attributes are not inherited across
    the separate workflow namespaces. Processing summaries inherit only the
    fixed summary keys; older explicit declarations remain readable.
    """
    groups = []
    group = h5obj if is_group(h5obj) else h5obj.parent
    while group.name != "/":
        groups.append(group)
        group = group.parent
    result = {}
    spectral_channels = (h5obj.name + "/").startswith(_SPECTRAL_CHANNEL_ROOTS)
    for group in reversed(groups):
        if not spectral_channels and group.name.strip("/") in _WORKFLOW_SUMMARY_KEYS:
            result.update({
                key: group.attrs[key]
                for key in processing_summary_keys(group.name)
                if key in group.attrs
            })
        for key in group.attrs.get(INHERITED_PROVENANCE_KEYS_ATTR, ()):
            result[key] = group.attrs[key]
    return result


def read_dataset_attrs(dataset: h5py.Dataset) -> dict[str, object]:
    """Return effective attributes for new and legacy EyeFlow datasets.

    Dataset-local values override the retained processing summary.
    """
    return {**inherited_provenance(dataset), **dict(dataset.attrs)}
