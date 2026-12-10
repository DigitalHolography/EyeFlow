"""PNG export entrypoint for shared velocity analysis diagnostics."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from input_output.writers.png import FigureArtifactWriter, ReportImagePaths
from utils.logger import Logger

from .common import PulseFigureContext, _matplotlib, _output_stem, _plt
from .correlation import _export_correlation_plots
from .flow_maps import _export_flow_maps
from .frequency_maps import _export_frequency_maps
from .profiles import export_cross_section_profile_artifacts
from .signals import _export_signal_plots
from .spectral import _export_spectral_plots
from .systole import _export_systole_plots
from .waveforms import _export_ri_pi_plots, _export_waveform_plots

if TYPE_CHECKING:
    from calculations.blood_flow_velocity import PerBeatAnalysisResult
    from pipelines.topology_core.outputs import VesselNeighborhoods
    from pipelines.velocity_analysis.models import VelocityAnalysis


PULSE_PNG_SUFFIXES = (
    "f_artery_graph.png",
    "f_vein_graph.png",
    "f_vessel_graph.png",
    "df_vessel_graph.png",
    "v_vessel_graph.png",
    "f_bkg_map.png",
    "f_bkg_colorBar.png",
    "f_bkg_reconstructed_map.png",
    "df_map_vessel.png",
    "df_colorBar_vessel.png",
    "df_map.png",
    "df_colorBar.png",
    "f_map.png",
    "f_map_colorbar.png",
    "artery_seg_map_bkg.png",
    "vein_seg_map_bkg.png",
    "seg_map_bkg_inner_neighborhood_bandratio_artery.png",
    "seg_map_bkg_inner_neighborhood_bandratio_vein.png",
    "seg_map_bkg_outer_neighborhood_moments_artery.png",
    "seg_map_bkg_outer_neighborhood_moments_vein.png",
    "map_df_vessel.png",
    "find_systoles_indices_artery.png",
    "find_systoles_indices_vein.png",
    "RI_v_artery.png",
    "PI_v_artery.png",
    "RI_v_vein.png",
    "PI_v_vein.png",
    "ArterialWaveformAnalysis_v_artery.png",
    "VenousWaveformAnalysis_v_vein.png",
    "ArterialSpectralAnalysis_v_artery.png",
    "ArterialSpectralAnalysis_Phase_v_artery.png",
    "VenousSpectralAnalysis_v_vein.png",
    "VenousSpectralAnalysis_Phase_v_vein.png",
    "syntheticSpectralAnalysis.png",
    "arterial_venous_msc.png",
    "arterial_venous_correlation.png",
    "detrended_signals.png",
    "lags.png",
    "Transfer_function_Velocity_AV_mod.png",
    "Transfer_function_Velocity_AV_phase.png",
    "ArterialVenous_Delay.png",
    "map_v_Artery.png",
    "map_v_Vein.png",
    "map_v_Vessel.png",
    "colorbar_v_Artery.png",
    "colorbar_v_Vein.png",
    "v_map.png",
    "histogramVelocityartery.png",
    "histogramVelocityartery_colorbar.png",
    "histogramVelocityvein.png",
    "histogramVelocityvein_colorbar.png",
    "AVGflowVideoCombined.png",
)

EXPORTERS = (
    _export_signal_plots,
    _export_frequency_maps,
    _export_systole_plots,
    _export_ri_pi_plots,
    _export_waveform_plots,
    _export_spectral_plots,
    _export_correlation_plots,
    _export_flow_maps,
)


def export_pulse_pngs(
    output,
    context: VelocityAnalysis,
    per_beat_result: PerBeatAnalysisResult,
    *,
    report_images: ReportImagePaths | None = None,
    moment0ff_average: np.ndarray | None = None,
    vessel_neighborhoods: VesselNeighborhoods | None = None,
) -> list[str]:
    """Export pulse-analysis PNGs for a velocity analysis run."""

    if not getattr(output, "available", False):
        return []
    _matplotlib()
    source_data = context.source_data
    source = source_data.source
    vessels = source.segmentation.vessels
    timing = source.holodoppler.timing
    velocity = context.velocity
    frame_count = int(velocity.continuous("artery", raw=True).size)
    pulse_context = PulseFigureContext(
        output=output,
        stem=_output_stem(output),
        time=np.arange(frame_count, dtype=np.float32) * np.float32(timing.dt_seconds),
        dt_seconds=float(timing.dt_seconds),
        moment0_average=np.asarray(
            velocity.maps.background_average,
            dtype=np.float32,
        ),
        artery_mask=np.asarray(vessels.artery, dtype=bool),
        vein_mask=np.asarray(vessels.vein, dtype=bool),
        section_mask=np.asarray(
            velocity.maps.section_mask,
            dtype=bool,
        ),
        velocity=velocity,
        per_beat_result=per_beat_result,
        moment0ff_average=moment0ff_average,
        vessel_neighborhoods=vessel_neighborhoods,
    )
    writer = FigureArtifactWriter(output, pulse_context.stem)
    paths: list[Path] = []
    for exporter in EXPORTERS:
        figures_before = set(_plt().get_fignums())
        try:
            paths.extend(exporter(writer, pulse_context))
        except Exception as exc:
            for number in set(_plt().get_fignums()) - figures_before:
                _plt().close(number)
            Logger.log_warning(f"Failed pulse PNG exporter {exporter.__name__}: {exc}")
    paths.extend(export_cross_section_profile_artifacts(writer, context))
    if report_images is not None:
        report_images.update(writer.artifacts)
    return [str(path) for path in paths]
