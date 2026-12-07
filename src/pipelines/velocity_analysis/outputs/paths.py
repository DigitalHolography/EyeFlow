"""Shared output-schema resolution for velocity-analysis serializers."""

from input_output.schema import EyeFlowOutputPaths
from input_output.schema.eyeflow_output import band_ratio_simple_waveform_paths


def resolve_output_paths(
    output_paths: EyeFlowOutputPaths | str | None,
) -> EyeFlowOutputPaths:
    if isinstance(output_paths, EyeFlowOutputPaths):
        return output_paths
    return EyeFlowOutputPaths.active(output_paths)


def waveform_metric_output_paths(values) -> tuple[EyeFlowOutputPaths, ...]:
    """Select the waveform correction paths published by velocity analysis."""
    canonical = EyeFlowOutputPaths.active()
    simple = band_ratio_simple_waveform_paths(canonical)
    if simple.artery_per_beat_filtered.velocity_signal in values:
        return canonical, simple
    return (canonical,)


__all__ = ["resolve_output_paths", "waveform_metric_output_paths"]
