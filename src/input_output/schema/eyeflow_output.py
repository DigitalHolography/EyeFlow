"""EyeFlow output HDF5 paths."""

from __future__ import annotations

from dataclasses import dataclass

EYEFLOW_V2_OUTPUT_SCHEMA = "eyeflow_v2"
_IMAGE_FEATURES_ROOT = "ImageFeatures"

VELOCITY_WORKFLOW_ROOTS = {
    "doppler_moments": "ProcessingMoments",
    "frequency_bands": "ProcessingBandRatio",
}
VELOCITY_WORKFLOW_FOLDERS = {
    "doppler_moments": "moments",
    "frequency_bands": "bandratio",
}


# (time domain, continuous source, Fourier reconstruction)
CHANNEL_VARIANTS = (
    ("Continuous", "Raw", False),
    ("Continuous", "Filtered", False),
    ("PerBeat", "Raw", False),
    ("PerBeat", "Filtered", False),
    ("PerBeat", "Raw", True),
    ("PerBeat", "Filtered", True),
)


def processing_path(path: str, root: str) -> str:
    """Map workflow-owned paths while leaving other shared roots unchanged."""
    normalized = str(path).replace("\\", "/").strip("/")
    if normalized == "ProcessingMoments" or normalized.startswith("ProcessingMoments/"):
        return root + normalized[len("ProcessingMoments"):]
    gradient_root = "ProcessingWidth/SpatialGradient/Moments"
    if root == "ProcessingBandRatio" and (
        normalized == gradient_root or normalized.startswith(gradient_root + "/")
    ):
        return "ProcessingWidth/SpatialGradient/BandRatio" + normalized[len(gradient_root):]
    return normalized


@dataclass(frozen=True)
class DopplerViewAnalysisOutputPaths:
    retinal_artery_velocity_signal: str
    retinal_vein_velocity_signal: str
    retinal_artery_velocity_signal_filtered: str
    retinal_vein_velocity_signal_filtered: str
    velocity_map_avg_masked: str
    fRMS_avg: str
    fRMS_bkg_avg: str
    beat_indices: str
    time_per_beat: str


@dataclass(frozen=True)
class SegmentVelocityOutputPaths:
    velocity_signal: str | None
    velocity_signal_filtered: str | None = None
    velocity_map_per_segment: str | None = None
    segments: str | None = None


@dataclass(frozen=True)
class VelocityPerBeatOutputPaths:
    velocity_signal: str
    velocity_signal_fft_abs: str
    velocity_signal_fft_arg: str
    velocity_signal_band_limited: str
    segment_velocity_signal: str | None = None
    segment_velocity_signal_band_limited: str | None = None


@dataclass(frozen=True)
class OpticDiscSegmentationOutputPaths:
    mask: str
    height: str
    width: str
    center: str


@dataclass(frozen=True)
class VesselSegmentationOutputPaths:
    mask: str
    inner_neighborhood: str
    branch_label_map: str
    segment_map: str
    segment_mask_area: str
    lumen_diameter: str
    delta_radius: str
    # inner_background: str
    outer_background: str
    bandratio_outer_background: str


@dataclass(frozen=True)
class ArterySegmentationOutputPaths(VesselSegmentationOutputPaths):
    outer_neighborhood: str


@dataclass(frozen=True)
class LateralitySegmentationOutputPaths:
    eye_laterality: str
    eye_laterality_confidence: str


@dataclass(frozen=True)
class SegmentationOutputPaths:
    optic_disc: OpticDiscSegmentationOutputPaths
    artery: ArterySegmentationOutputPaths
    vein: VesselSegmentationOutputPaths
    laterality: LateralitySegmentationOutputPaths
    pixel_pitch_m: str
    gaps: str
    gaps_legacy: str
    gaps_from_m0ff: str


@dataclass(frozen=True)
class VesselBloodVolumeRateOutputPaths:
    dynamic_edges: str
    static_edges: str
    masked_edges: str
    total_masked_edges: str


@dataclass(frozen=True)
class BloodVolumeRateOutputPaths:
    artery: VesselBloodVolumeRateOutputPaths
    vein: VesselBloodVolumeRateOutputPaths


@dataclass(frozen=True)
class VelocityProfileOutputPaths:
    transverse_velocity_profile_unmasked: str
    transverse_velocity_profile_masked: str
    longitudinal_velocity_profile_unmasked: str
    longitudinal_velocity_profile_masked: str
    transverse_velocity_profile_unmasked_meaned: str
    transverse_velocity_profile_masked_meaned: str
    longitudinal_velocity_profile_unmasked_meaned: str
    longitudinal_velocity_profile_masked_meaned: str
    transverse_velocity_profile_fft_unmasked: str | None = None
    transverse_velocity_profile_fft_masked: str | None = None

@dataclass(frozen=True)
class CardiacCycleOutputPaths:
    systolic_peak_frame_indices: str
    systolic_cycle_duration_seconds: str
    spectral_fundamental_frequency_hz: str
    spectral_heart_rate_bpm: str
    spectral_heart_rate_standard_error_bpm: str
    spectral_period_seconds: str


@dataclass(frozen=True)
class GapQcOutputPaths:
    root: str
    data_completeness: str
    valley_repeatability: str
    sei_beat_sensitivity: str
    potential_motion_contamination: str
    spatial_support_quality: str


@dataclass(frozen=True)
class EyeFlowOutputPaths:
    name: str
    analysis: DopplerViewAnalysisOutputPaths
    artery_segments: SegmentVelocityOutputPaths
    vein_segments: SegmentVelocityOutputPaths
    artery_per_beat: VelocityPerBeatOutputPaths
    vein_per_beat: VelocityPerBeatOutputPaths
    artery_per_beat_filtered: VelocityPerBeatOutputPaths
    vein_per_beat_filtered: VelocityPerBeatOutputPaths
    segmentation: SegmentationOutputPaths
    artery_velocity_profiles: VelocityProfileOutputPaths
    vein_velocity_profiles: VelocityProfileOutputPaths
    cardiac_cycle: CardiacCycleOutputPaths
    displacement_map_root: str
    displacement_profiles_root: str
    displacement_metrics_root: str
    spatial_gradient_profiles_root: str
    spatial_gradient_metrics_root: str
    velocity_profile_analysis_root: str
    waveform_shape_metrics_root: str
    absolute_waveform_metrics_root: str
    lowrank_waveform_decomposition_root: str
    meta_root: str
    pixel_pitch_camera_m: str
    app_versions: str
    sampling_frequency_hz: str
    blood_volume_rate: BloodVolumeRateOutputPaths
    spectrograms_frequency_bin_table: str
    spectrograms_spatial_average: str
    spectrograms_spatial_median: str
    spectrograms_masked: str
    spectrograms_masked_per_beat: str
    spectrograms_masked_time_aggregated_median: str
    spectrograms_masked_time_aggregated_median_beat: str
    spectrograms_masked_time_aggregated_median_early: str
    spectrograms_masked_time_aggregated_median_late: str
    spectrograms_masked_time_aggregated_std: str
    spectrograms_masked_time_aggregated_std_early: str
    spectrograms_masked_time_aggregated_std_late: str
    spectrograms_masked_metrics_root: str
    spectrograms_masked_qc: GapQcOutputPaths
    spectrograms_masked_per_beat_band_limited: str
    spectrograms_masked_per_beat_svd_continuous: str

    @staticmethod
    def vessel_channels_root(
        method: str, vessel: str, *, period: str = "PerBeat", scope: str = "Segments",
        signal: str = "Raw", band_limited: bool = False,
    ) -> str:
        """Return the spectral channel group beside the corresponding velocity signal."""
        if vessel not in ("artery", "vein") or scope not in ("Global", "Segments"):
            raise ValueError(f"Unknown vessel or scope: {vessel}, {scope}")
        if (period, signal, band_limited) not in CHANNEL_VARIANTS:
            raise ValueError(f"Unknown channel variant: {period}, {signal}, {band_limited}")
        base = f"{VELOCITY_WORKFLOW_ROOTS[method]}/Velocity/{period}/{scope}/{signal}"
        if band_limited:
            base += "/BandLimited"
        return f"{base}/{vessel.capitalize()}"

    @staticmethod
    def active(name: EyeFlowOutputPaths | str | None = None) -> "EyeFlowOutputPaths":
        if isinstance(name, EyeFlowOutputPaths):
            return name
        if name is not None and name != EYEFLOW_V2_OUTPUT_SCHEMA:
            raise ValueError(
                f"Unknown EyeFlow output schema '{name}'. "
                f"Known: {EYEFLOW_V2_OUTPUT_SCHEMA}."
            )
        return EYEFLOW_V2_OUTPUT


def _segmentation_paths(root: str) -> SegmentationOutputPaths:
    bandratio_root = f"{VELOCITY_WORKFLOW_ROOTS['frequency_bands']}/{root}"
    return SegmentationOutputPaths(
        optic_disc=OpticDiscSegmentationOutputPaths(
            mask=f"{root}/OpticDisc/Mask/value",
            height=f"{root}/OpticDisc/Height/value",
            width=f"{root}/OpticDisc/Width/value",
            center=f"{root}/OpticDisc/Center/value",
        ),
        artery=ArterySegmentationOutputPaths(
            mask=f"{root}/Artery/Mask/value",
            outer_neighborhood=f"{root}/Artery/Mask/OuterNeighborhood",
            inner_neighborhood=f"{root}/Artery/Mask/InnerNeighborhood",
            branch_label_map=f"{root}/Artery/BranchLabelMap/value",
            segment_map=f"{root}/Artery/SegmentMap/value",
            segment_mask_area=f"{root}/Artery/SegmentMaskArea/value",
            lumen_diameter=f"{root}/Artery/LumenDiameter/value",
            delta_radius=f"{root}/Artery/DeltaRadius/value",
            # inner_background=f"{root}/Artery/Inner_bkg",
            outer_background=f"{root}/Artery/Outer_bkg",
            bandratio_outer_background=f"{bandratio_root}/Artery/Outer_bkg",
        ),
        vein=VesselSegmentationOutputPaths(
            mask=f"{root}/Vein/Mask/value",
            inner_neighborhood=f"{root}/Vein/Mask/InnerNeighborhood",
            branch_label_map=f"{root}/Vein/BranchLabelMap/value",
            segment_map=f"{root}/Vein/SegmentMap/value",
            segment_mask_area=f"{root}/Vein/SegmentMaskArea/value",
            lumen_diameter=f"{root}/Vein/LumenDiameter/value",
            delta_radius=f"{root}/Vein/DeltaRadius/value",
            # inner_background=f"{root}/Vein/Inner_bkg",
            outer_background=f"{root}/Vein/Outer_bkg",
            bandratio_outer_background=f"{bandratio_root}/Vein/Outer_bkg",
        ),
        laterality=LateralitySegmentationOutputPaths(
            eye_laterality=f"{root}/Laterality/EyeLaterality",
            eye_laterality_confidence=(
                f"{root}/Laterality/EyeLateralityConfidence"
            ),
        ),
        pixel_pitch_m=f"{root}/PixelPitchImage_m",
        gaps=f"{root}/Gaps/Mask",
        gaps_legacy=f"{root}/Gaps/Legacy",
        gaps_from_m0ff=f"{root}/Gaps/GapsFromM0ff",
    )


def _blood_volume_rate_paths(root: str) -> BloodVolumeRateOutputPaths:
    def vessel(name: str) -> VesselBloodVolumeRateOutputPaths:
        vessel_root = f"{root}/{name}"
        return VesselBloodVolumeRateOutputPaths(
            dynamic_edges=f"{vessel_root}/dynamicEdges/value",
            static_edges=f"{vessel_root}/staticEdges/value",
            masked_edges=f"{vessel_root}/maskedEdges/value",
            total_masked_edges=f"{vessel_root}/totalMaskedEdges/value",
        )

    return BloodVolumeRateOutputPaths(
        artery=vessel("Artery"),
        vein=vessel("Vein"),
    )


def _velocity_profile_paths(
    root: str,
    *,
    fft_root: str,
) -> VelocityProfileOutputPaths:
    return VelocityProfileOutputPaths(
        transverse_velocity_profile_fft_unmasked=(
            f"{fft_root}/TransverseVelocityProfileUnmasked"
        ),
        transverse_velocity_profile_fft_masked=(
            f"{fft_root}/TransverseVelocityProfileMasked"
        ),
        transverse_velocity_profile_unmasked=(
            f"{root}/Transversal/Unmasked/VelocityProfile/value"
        ),
        transverse_velocity_profile_masked=(
            f"{root}/Transversal/Masked/VelocityProfile/value"
        ),
        longitudinal_velocity_profile_unmasked=(
            f"{root}/Longitudinal/Unmasked/VelocityProfile/value"
        ),
        longitudinal_velocity_profile_masked=(
            f"{root}/Longitudinal/Masked/VelocityProfile/value"
        ),
        transverse_velocity_profile_unmasked_meaned=(
            f"{root}/Transversal/Unmasked/VelocityProfileMeaned/value"
        ),
        transverse_velocity_profile_masked_meaned=(
            f"{root}/Transversal/Masked/VelocityProfileMeaned/value"
        ),
        longitudinal_velocity_profile_unmasked_meaned=(
            f"{root}/Longitudinal/Unmasked/VelocityProfileMeaned/value"
        ),
        longitudinal_velocity_profile_masked_meaned=(
            f"{root}/Longitudinal/Masked/VelocityProfileMeaned/value"
        ),
    )


CARDIAC_CYCLE_OUTPUT = CardiacCycleOutputPaths(
    systolic_peak_frame_indices="ProcessingMoments/CardiacCycle/Systole/PeakFrameIndices/value",
    systolic_cycle_duration_seconds=(
        "ProcessingMoments/CardiacCycle/Systole/CycleDurationSeconds/value"
    ),
    spectral_fundamental_frequency_hz=(
        "ProcessingMoments/CardiacCycle/Spectral/FundamentalFrequencyHz/value"
    ),
    spectral_heart_rate_bpm="ProcessingMoments/CardiacCycle/Spectral/HeartRateBpm/value",
    spectral_heart_rate_standard_error_bpm=(
        "ProcessingMoments/CardiacCycle/Spectral/HeartRateStandardErrorBpm/value"
    ),
    spectral_period_seconds="ProcessingMoments/CardiacCycle/Spectral/PeriodSeconds/value",
)


EYEFLOW_V2_OUTPUT = EyeFlowOutputPaths(
    name=EYEFLOW_V2_OUTPUT_SCHEMA,
    analysis=DopplerViewAnalysisOutputPaths(
        retinal_artery_velocity_signal="ProcessingMoments/Velocity/Continuous/Global/Raw/ArterySignal",
        retinal_vein_velocity_signal="ProcessingMoments/Velocity/Continuous/Global/Raw/VeinSignal",
        retinal_artery_velocity_signal_filtered=(
            "ProcessingMoments/Velocity/Continuous/Global/Filtered/ArterySignal"
        ),
        retinal_vein_velocity_signal_filtered=(
            "ProcessingMoments/Velocity/Continuous/Global/Filtered/VeinSignal"
        ),
        velocity_map_avg_masked="ProcessingMoments/Maps/VelocityAverageMasked/value",
        fRMS_avg="ProcessingMoments/Maps/FRMSAverage/value",
        fRMS_bkg_avg="ProcessingMoments/Maps/FRMSBackgroundAverage/value",
        beat_indices="ProcessingMoments/CardiacCycle/Systole/PeakFrameIndices/value",
        time_per_beat="ProcessingMoments/CardiacCycle/Systole/CycleDurationSeconds/value",
    ),
    artery_segments=SegmentVelocityOutputPaths(
        velocity_signal="ProcessingMoments/Velocity/Continuous/Segments/Raw/ArterySignal",
        velocity_signal_filtered=(
            "ProcessingMoments/Velocity/Continuous/Segments/Filtered/ArterySignal"
        ),
        velocity_map_per_segment="ProcessingMoments/VelocityMapPerSegment/Artery",
        segments=f"{_IMAGE_FEATURES_ROOT}/Artery/Segments",
    ),
    vein_segments=SegmentVelocityOutputPaths(
        velocity_signal="ProcessingMoments/Velocity/Continuous/Segments/Raw/VeinSignal",
        velocity_signal_filtered=(
            "ProcessingMoments/Velocity/Continuous/Segments/Filtered/VeinSignal"
        ),
        velocity_map_per_segment="ProcessingMoments/VelocityMapPerSegment/Vein",
        segments=f"{_IMAGE_FEATURES_ROOT}/Vein/Segments",
    ),
    artery_per_beat=VelocityPerBeatOutputPaths(
        velocity_signal="ProcessingMoments/Velocity/PerBeat/Global/Raw/ArterySignal",
        velocity_signal_fft_abs="ProcessingMoments/Velocity/PerBeat/Global/Raw/FFTAbs/ArterySignal",
        velocity_signal_fft_arg="ProcessingMoments/Velocity/PerBeat/Global/Raw/FFTPhase/ArterySignal",
        velocity_signal_band_limited="ProcessingMoments/Velocity/PerBeat/Global/Raw/BandLimited/ArterySignal",
        segment_velocity_signal="ProcessingMoments/Velocity/PerBeat/Segments/Raw/ArterySignal",
        segment_velocity_signal_band_limited="ProcessingMoments/Velocity/PerBeat/Segments/Raw/BandLimited/ArterySignal",
    ),
    vein_per_beat=VelocityPerBeatOutputPaths(
        velocity_signal="ProcessingMoments/Velocity/PerBeat/Global/Raw/VeinSignal",
        velocity_signal_fft_abs="ProcessingMoments/Velocity/PerBeat/Global/Raw/FFTAbs/VeinSignal",
        velocity_signal_fft_arg="ProcessingMoments/Velocity/PerBeat/Global/Raw/FFTPhase/VeinSignal",
        velocity_signal_band_limited="ProcessingMoments/Velocity/PerBeat/Global/Raw/BandLimited/VeinSignal",
        segment_velocity_signal="ProcessingMoments/Velocity/PerBeat/Segments/Raw/VeinSignal",
        segment_velocity_signal_band_limited="ProcessingMoments/Velocity/PerBeat/Segments/Raw/BandLimited/VeinSignal",
    ),
    artery_per_beat_filtered=VelocityPerBeatOutputPaths(
        velocity_signal="ProcessingMoments/Velocity/PerBeat/Global/Filtered/ArterySignal",
        velocity_signal_fft_abs="ProcessingMoments/Velocity/PerBeat/Global/Filtered/FFTAbs/ArterySignal",
        velocity_signal_fft_arg="ProcessingMoments/Velocity/PerBeat/Global/Filtered/FFTPhase/ArterySignal",
        velocity_signal_band_limited="ProcessingMoments/Velocity/PerBeat/Global/Filtered/BandLimited/ArterySignal",
        segment_velocity_signal="ProcessingMoments/Velocity/PerBeat/Segments/Filtered/ArterySignal",
        segment_velocity_signal_band_limited="ProcessingMoments/Velocity/PerBeat/Segments/Filtered/BandLimited/ArterySignal",
    ),
    vein_per_beat_filtered=VelocityPerBeatOutputPaths(
        velocity_signal="ProcessingMoments/Velocity/PerBeat/Global/Filtered/VeinSignal",
        velocity_signal_fft_abs="ProcessingMoments/Velocity/PerBeat/Global/Filtered/FFTAbs/VeinSignal",
        velocity_signal_fft_arg="ProcessingMoments/Velocity/PerBeat/Global/Filtered/FFTPhase/VeinSignal",
        velocity_signal_band_limited="ProcessingMoments/Velocity/PerBeat/Global/Filtered/BandLimited/VeinSignal",
        segment_velocity_signal="ProcessingMoments/Velocity/PerBeat/Segments/Filtered/VeinSignal",
        segment_velocity_signal_band_limited="ProcessingMoments/Velocity/PerBeat/Segments/Filtered/BandLimited/VeinSignal",
    ),
    segmentation=_segmentation_paths(_IMAGE_FEATURES_ROOT),
    artery_velocity_profiles=_velocity_profile_paths(
        "ProcessingMoments/VelocityProfiles/Artery",
        fft_root="ProcessingMoments/VelocityProfilesFFT/Artery",
    ),
    vein_velocity_profiles=_velocity_profile_paths(
        "ProcessingMoments/VelocityProfiles/Vein",
        fft_root="ProcessingMoments/VelocityProfilesFFT/Vein",
    ),
    cardiac_cycle=CARDIAC_CYCLE_OUTPUT,
    displacement_map_root="ProcessingWidth/Displacement/Map",
    displacement_profiles_root="ProcessingWidth/Displacement/Profiles",
    displacement_metrics_root="ProcessingWidth/Displacement/Metrics",
    spatial_gradient_profiles_root="ProcessingWidth/SpatialGradient/Moments/Profiles",
    spatial_gradient_metrics_root="ProcessingWidth/SpatialGradient/Moments/Metrics",
    velocity_profile_analysis_root="ProcessingMoments/VelocityProfileAnalysis",
    waveform_shape_metrics_root="ProcessingMoments/Metrics/waveform_shape_metrics",
    absolute_waveform_metrics_root="ProcessingMoments/Metrics/absolute_waveform_metrics",
    lowrank_waveform_decomposition_root=(
        "ProcessingMoments/Metrics/lowrank_waveform_decomposition"
    ),
    meta_root="Meta",
    pixel_pitch_camera_m="Meta/PixelPitchCamera_m",
    app_versions="Meta/AppVersions",
    sampling_frequency_hz="Meta/SamplingFrequencyHz/value",
    blood_volume_rate=_blood_volume_rate_paths("ProcessingMoments/BloodVolumeRate"),
    spectrograms_frequency_bin_table="ProcessingSpectrograms/FrequencyBinTable",
    spectrograms_spatial_average="ProcessingSpectrograms/Global/SpatialAverage",
    spectrograms_spatial_median="ProcessingSpectrograms/Global/SpatialMedian",
    spectrograms_masked="ProcessingSpectrograms/Gaps/SpatialMedian",
    spectrograms_masked_per_beat="ProcessingSpectrograms/Gaps/PerBeat/Raw",
    spectrograms_masked_time_aggregated_median=(
        "ProcessingSpectrograms/Gaps/TimeAggregated/MedianPhaseBeat"
    ),
    spectrograms_masked_time_aggregated_median_beat=(
        "ProcessingSpectrograms/Gaps/TimeAggregated/MedianBeat"
    ),
    spectrograms_masked_time_aggregated_median_early=(
        "ProcessingSpectrograms/Gaps/TimeAggregated/MedianPhaseBeatEarly"
    ),
    spectrograms_masked_time_aggregated_median_late=(
        "ProcessingSpectrograms/Gaps/TimeAggregated/MedianPhaseBeatLate"
    ),
    spectrograms_masked_time_aggregated_std="ProcessingSpectrograms/Gaps/TimeAggregated/StdBeat",
    spectrograms_masked_time_aggregated_std_early="ProcessingSpectrograms/Gaps/TimeAggregated/StdBeatEarly",
    spectrograms_masked_time_aggregated_std_late="ProcessingSpectrograms/Gaps/TimeAggregated/StdBeatLate",
    spectrograms_masked_metrics_root="ProcessingSpectrograms/Gaps/Metrics",
    spectrograms_masked_qc=GapQcOutputPaths(
        root="ProcessingSpectrograms/Gaps/QC",
        data_completeness="ProcessingSpectrograms/Gaps/QC/DataCompleteness",
        valley_repeatability="ProcessingSpectrograms/Gaps/QC/ValleyRepeatability",
        sei_beat_sensitivity="ProcessingSpectrograms/Gaps/QC/SEIBeatSensitivity",
        potential_motion_contamination="ProcessingSpectrograms/Gaps/QC/PotentialMotionContamination",
        spatial_support_quality="ProcessingSpectrograms/Gaps/QC/SpatialSupportQuality",
    ),
    spectrograms_masked_per_beat_band_limited="ProcessingSpectrograms/Gaps/PerBeat/BandLimited",
    spectrograms_masked_per_beat_svd_continuous="ProcessingSpectrograms/Gaps/PerBeat/SVDContinuous",
)
