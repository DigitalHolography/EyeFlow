# Data contracts

This page describes the stable boundaries between HD, DV, and EyeFlow. For an
exact path or attribute, use the executable schemas in
`src/input_output/schema/`; for a numerical definition, use its calculation or
pipeline implementation and focused tests. Do not copy path strings into new
consumers.

## Run layout

A `sample.holo` marker normally identifies these companions and output:

```text
<parent>/sample.holo
<parent>/sample/sample_HD/h5/sample_HD_output.h5
<parent>/sample/sample_DV/h5/sample_DV.h5
<parent>/sample/sample_EF/h5/sample_EF.h5
```

The marker may also live at `<parent>/sample/sample.holo`, alongside the HD
and DV directories. If both directory levels contain companion folders, the
conventional layout with the run directory next to the marker takes precedence.

Optional HD and DV JSON sidecars live beside their `h5` directories. The
preferred HDF5 filename wins; if absent, exactly one valid `.h5` or `.hdf5`
file is accepted. Normal runs require both companions. Folder discovery also
accepts a matching `sample/` directory without a marker, including the selected
directory itself. It never creates a `.holo` file. Marker and folder references
to one run are deduplicated. Text lists, recursive folders, and ZIP inputs are
expanded before shared run validation. See `src/input_output/runs/` for the
exact discovery and list syntax.

`HoloRunLayout.input_path` is the actual selection shown in progress and errors;
`holo_path` is the naming anchor even for marker-free runs. Validation rejects
missing or ambiguous companions before `execute_run` replaces an existing
EyeFlow output directory.

## HD source

HD moments and frequency-band videos are lazy numeric `(frame, y, x)` datasets.
The external aliases belong to `schema/holodoppler.py`:

| Source | HDF5 path | Use |
|---|---|---|
| Zeroth and second moments | `/moment0`, `/moment2` (legacy `/M0`, `/M2`) | Moments velocity |
| Flat-field zeroth moment | `/moment0ff` (legacy `/M0FF`) | Optional gap and spatial-gradient analyses and vessel velocity map backgrounds |
| LF and HF bands | `/band_<i>_<n>_<m>` | Band-ratio velocity; first and last numeric ranges |
| Spectral video | `/spectrograms` | Optional shared spectral analysis |
| Registration and Zernike metadata | `/registration`, `/zernike_coefs_radians` | Optional pass-through |

Band videos must have the same 3-D shape and finite numeric samples. The
velocity estimator replaces finite negative LF/HF samples with zero in each
working chunk and warns; source data is unchanged. Zero LF gives ratio zero.

A usable `/spectrograms` is a real numeric 4-D dataset with exported axes
`(time, freq, y, x)`. Older HD exports may have a group of that name; the group
means the optional video is unavailable. A present dataset with invalid rank or
dtype fails spectral validation. Spectral values may be negative after HD
registration and are not clamped at input. Spectral spatial dimensions may
differ from moment and DV dimensions. Gap support is resized to the spectral
`(y, x)` grid with nearest-neighbor pixel-center sampling. Spectral reductions
apply this support in native HD coordinates; published segmentation uses the
EyeFlow orientation below.

Frequency calibration uses HD `batch_size` as the FFT length, `sampling_freq`,
and HD's selected frequency range and binning. The signed bin table remains in
export order, positive bins followed by negative bins. If selection bounds are
missing, use the full FFT range `(start=0, end=0.5)`; do not infer a crop from
output bin count. `calculations/math/frequency.py` owns the conversion. Invalid
calibration omits calibrated tables, metrics, and frequency figures while
retaining available power spectra.

Frame interval is `batch_stride / sampling_freq` seconds. The HD `pixel_pitch`
JSON value is `[x, y]` in metres and is exported to `/Meta/PixelPitchCamera_m`
when available. EyeFlow requires approximately equal axis values when using
the HD pitch for retinal measurements.

## DV source and spatial alignment

DV arrays are native `(y, x)`. `readers/canonical.py` aligns all masks and
optic-disc geometry to the HD frame together; downstream code must not add
independent transposes. Required artery and vein masks are
`/segmentation/Retina/artery_mask` and `/segmentation/Retina/vein_mask`.
Optional sources include retinal logits, choroid vessel mask, labeled vessels,
and optic-disc mask, center, width, and height. The retinal logits use `> 0.1`
for vessel support; choroid mask uses nonzero. Missing or malformed optional
sources have different policies: absence may skip a dependent product, while a
present malformed source fails validation.

The JSON setting `pixel_pitch_source` defaults to `"optic_disc"`. EyeFlow
divides the 1.921 mm reference height by the disc height in pixels after
alignment to the HD frame. A usable disc mask supplies its vertical span
when the height is missing. Set the preference to `"hd"` to try the HD pitch
first. EyeFlow uses the other source when the preferred source is missing.
Physical vessel measurements use the scalar isotropic pitch written in metres
to `/ImageFeatures/PixelPitchImage_m` with its source and any reference height.

When DopplerView provides a center, width, and height, EyeFlow can reconstruct
the ellipse for the published optic-disc mask and capillary gap support.
Without usable disc geometry, EyeFlow uses the HD pitch for measurements
and for the size of the centered 1.921 mm fallback circle. The centered
fallback disables vein measurement while retaining vein background support.
At least one pitch source is required.

Calculations use native `(y, x)` masks alongside HD images. Output
segmentation and 2-D maps flip Y once and transpose to EyeFlow's lower-left
`(x, y)` frame. The output `dimDesc` records the published axes. Do not infer
alignment from equal or swapped dimensions alone.

Shared topology writes vessel neighborhoods for every velocity workflow.
`/ImageFeatures/Artery/Mask/OuterNeighborhood` is the dilated artery mask XOR
the artery mask. `/ImageFeatures/Artery/Mask/InnerNeighborhood` is the eroded
artery mask XOR the artery mask. `/ImageFeatures/Vein/Mask/InnerNeighborhood`
applies the same erosion rule to the vein mask. These masks use a 2-pixel disk
and are stored as `uint8` 0/1 in the lower-left `(x, y)` frame. For both artery
and vein, `png/masks/` contains native-orientation PNGs named
`<stem>_outer_neighborhood_<vessel>.png` and `<stem>_inner_neighborhood_<vessel>.png`.

## Gap support and spectra

`topology_core` can produce three gap masks:

| Output under `/ImageFeatures/Gaps` | Meaning |
|---|---|
| `Legacy` | Retinal/choroid vessel and optic-disc exclusion within the central cutoff |
| `GapsFromM0ff` | White gaps after flat-field temporal median, contrast enhancement, bright-vessel threshold, and dilation |
| `Mask` | Intersection of available gap supports, with central cutoff and optic-disc exclusion |

`Mask` is the downstream gap support. Missing `moment0ff` uses `Legacy`; missing
retinal or choroid support may use `GapsFromM0ff`. If both are unavailable,
`Mask` is omitted. `GapsFromM0ff` itself remains full-field. All published masks
are `uint8` 0/1 with `original_class="bool"`, `unit="1"`, and `(x, y)` axes.
The numerical operations and fallback parameters live in
`calculations/topology/` and `pipelines/topology_core/`.

Annular vessel measurements use `number_of_radii_in_half_diagonal` (default 42,
including intermediate annuli). Stride is the image half-diagonal divided by
this count, and thickness is twice the stride. Starts extend to the farthest
image corner from the optic-disc center; outer boundaries retain full thickness.
See [annulus sampling](annulus_sampling.md)
for geometry, saved-configuration migration, terminal sections, diagnostic
imagery, and the implications of correlated spatial samples.

The hidden `low_freq_spectra` pipeline runs once after scheduled velocity work
when `/spectrograms` is available. Shared products use
`/ProcessingSpectrograms`, without workflow copies:

| Product | Axes and meaning |
|---|---|
| `Global/SpatialAverage`, `Global/SpatialMedian` | `(time, freq)` whole-frame reductions |
| `FrequencyBinTable` | `(freq,)` signed calibrated centers in kHz |
| `Gaps/SpatialMedian` | `(time, freq)` median over included gap pixels |
| `Gaps/PerBeat/Raw`, `BandLimited` | `(phase, freq, beat)` aligned and optionally Fourier-filtered spectra |
| `Gaps/PerBeat/SVDContinuous` | `(beat * phase, freq)` concatenated filtered beats |
| `Gaps/TimeAggregated/MedianPhaseBeat` | `(freq,)` median over valid phase and beat samples |
| `Gaps/TimeAggregated/MedianBeat` | `(phase, freq)` median across beats |
| `Gaps/TimeAggregated/MedianPhaseBeatEarly`, `MedianPhaseBeatLate` | `(freq,)` phase-window medians of `MedianBeat` |
| `Gaps/TimeAggregated/StdBeat`, `StdBeatEarly`, `StdBeatLate` | `(freq,)` population STD across per-beat phase medians |
| `Gaps/Metrics`, `Gaps/QC` | Calibrated descriptors and descriptive quality measures |

A nonfinite included pixel makes its spatial reduction NaN; excluded pixels do
not matter. Negative finite spatial reductions are clamped to zero afterward.
An empty gap mask skips gap products while whole-frame products remain. Gap
spectra use detected Doppler moments timing from an available velocity workflow.
Without detected timing, spatial products remain and beat products are omitted.
Beats are resampled to 128 phases in `[0, 1)` without interpolation across NaNs.
Early and late windows are closed `[0, 1/3]` and `[1/3, 1]`; a boundary sample
can belong to both. Aggregations ignore NaNs and retain NaN where no valid
samples exist. `BandLimited` uses signed reconstruction and the configured
harmonic count; it differs from velocity's magnitude reconstruction.

Metric definitions, their selection evidence, invalid-value rules, and units
are in [spectral metric selection](spectral_metric_selection.md). QC is
descriptive: it does not reject beats or change metrics. The source pipeline's
`metrics.py`, `qc.py`, and focused tests own exact dataset lists and metadata.

## Velocity workflows

The persisted `velocity_estimation_method` setting selects `doppler_moments`,
`bandratio`, or `both` (default). `frequency_bands` is an accepted legacy setting
alias and the internal band workflow identifier. Only selected workflows
publish velocity products. The two velocity estimators use different inputs:

- Moments derive RMS frequency as `sqrt(M2 / spatial_mean(M0))`, flooring the
  denominator at float32 epsilon and preserving NaNs.
- Bands convert `HF / LF` to RMS Hz using the explicit
  `band_ratio_frequency_scale_hz` calibration. Zero LF maps to zero; finite
  negative inputs are clamped only in the estimator.

Both dilate the vessel support with a 2-pixel disk by default, fill the
resulting region with Telea, and convert the signed RMS difference to
**physical velocity in mm/s**. Provenance records the mask operation and
Both dilate the vessel support with a 2-pixel disk by default, fill the
resulting region with Telea, and convert the signed RMS difference to
**physical velocity in mm/s**. Provenance records the mask operation and
radius. Unfilled finite pixels retain their measured frequency. Vessel
averages use the original measurement masks, so unfilled finite vessel
pixels contribute zero to the corrected signal.

Both workflows use `v = C * wavelength_m * delta_sigma_hz * 1000` in mm/s.
The JSON setting `velocity_conversion_mode` defaults to `"default"` with
`C = 8`. The `"experimental"` mode uses `C = 2 / NA`. Velocity provenance
records the selected mode and the coefficient used.

The shared `/ImageFeatures/Artery` and `/ImageFeatures/Vein` groups store
Doppler moments' `Outer_bkg` when the inputs yield a reconstruction. A
successful selected BandRatio workflow writes `Outer_bkg` in both vessel
groups under `/ProcessingBandRatio/ImageFeatures`. Each map is a losslessly
compressed float32 image in lower-left `(x, y)` order. It contains
time-averaged reconstructed RMS frequency in Hz within the dilated vessel
footprint, clipped to the reconstruction mask, and NaN elsewhere.
The shared `/ImageFeatures/Artery` and `/ImageFeatures/Vein` groups store
Doppler moments' `Outer_bkg` when the inputs yield a reconstruction. A
successful selected BandRatio workflow writes `Outer_bkg` in both vessel
groups under `/ProcessingBandRatio/ImageFeatures`. Each map is a losslessly
compressed float32 image in lower-left `(x, y)` order. It contains
time-averaged reconstructed RMS frequency in Hz within the dilated vessel
footprint, clipped to the reconstruction mask, and NaN elsewhere.

BandRatio scales each frame's unmasked background peak to 1000 for Telea,
then restores Hz before checking the fill and computing velocity. This limits
the effect of Telea's additive gradient term at sub-Hz input values.

A debug log entry lists the zero-based indices of frames
where Telea produced a non-finite background pixel or a filled pixel beyond
the measured background range plus a tolerance. The range uses finite
unmasked pixels from that frame, with 5% of its largest absolute value added
as tolerance at each end. Repaired frames remain in the velocity summaries
and timing analysis.

When velocity analysis exports pulse figures, `f_bkg_map.png` shows the
time-averaged background over the full field. `f_bkg_reconstructed_map.png`
shows the same average in the filled region, where it has finite values.
The full-field RMS frequency map `<stem>_f_map_<workflow>.png` has a grayscale
colorbar in kHz saved as `<stem>_f_map_colorbar_<workflow>` in PNG and EPS.
For each vessel, BandRatio writes
`<stem>_seg_map_bkg_outer_neighborhood_bandratio_<vessel>.png` and Doppler
`<stem>_seg_map_bkg_outer_neighborhood_bandratio_<vessel>.png` and Doppler
moments writes `<stem>_seg_map_bkg_outer_neighborhood_moments_<vessel>.png`.
Each workflow saves its overlays in its own folder (`png/bandratio/` or
`png/moments/`) and marks the outer neighborhood in pure green.
The vessel background maps and overlays fill the image frame without
Each workflow saves its overlays in its own folder (`png/bandratio/` or
`png/moments/`) and marks the outer neighborhood in pure green.
The vessel background maps and overlays fill the image frame without
white padding.
Both workflows use the full vessel area within the analysis section for
standalone and combined velocity histograms, including GIFs.
Sections with no remaining finite samples show empty histograms.
Each workflow exports horizontal PNG and EPS velocity colorbars named
`<stem>_colorbar_v_Artery_<workflow>` and `<stem>_colorbar_v_Vein_<workflow>`.
It also exports horizontal PNG and EPS colorbars for the artery and vein
heatmaps as `<stem>_histogramVelocity{vessel}_colorbar_<workflow>`. A value of
1 marks that vessel's largest bin count across the recording, and 0 marks an
empty bin. The standalone and combined heatmaps use the same scale.

Systole detection uses Doppler moments velocity for both workflows. A
band-ratio-only run uses M0 and M2 for timing when available.
If Doppler moments cannot provide detected boundaries, velocity analysis uses
one full-record fallback cycle. Each workflow uses its own velocity signals
for downstream analyses and writes to `/ProcessingMoments` or
`/ProcessingBandRatio`. The timing datasets record the detection method and
vessel source. The workflows share segmentation and gap spectra. Legacy
dimensionless velocity metadata is invalid.
A failed method does not erase the other's accepted products; run status and
failure attributes identify partial results.

## Continuous and beat-resolved spectral channels

The optional [arterial_channels export](arterial-channels.md) stores global
and segment measurements under `Velocity/{Continuous,PerBeat}/{Global,Segments}`.
Both scopes have `Raw` and `Filtered` sources. For `PerBeat`, each also has
a `BandLimited` reconstruction using EyeFlow's velocity magnitude convention.
Continuous axes are `(frame,)` and `(frame,k,r)`. The 97-phase per-beat axes
are `(b,t)` and `(t,b,k,r)` respectively. Global pools powers over the unique
sampled pixels of each vessel class before forming widths or ratios.
Find `sigma`, `sigma_W` and `sigma_bkg` under `/ProcessingMoments` in kHz.
Find `R`, `R_W` and `R_bkg` under `/ProcessingBandRatio` as dimensionless ratios.
These groups carry their own HD source, unit and timing metadata, independent
of the parent velocity conversion. Both methods share the same segment grid
within a vessel class. Both vessel classes use the same arterial beat times.
Each `PerBeat/Segments/Raw/{Artery,Vein}` group contains a Boolean
`wall_mask` on lower-left `(x,y)` axes for the
sampled bilateral strips one pixel inside the original DopplerView mask.
The background exclusion still extends two pixels outward. The same groups
store `vessel_width_px` (px), `wall_area_fraction` (dimensionless) and
`core_area_px2` (px²) on each vessel class's native `(k,r)` grid. See
[segment geometry](arterial-channels.md#segment-geometry) for the sampling
and missing-value rules. PNGs show sampled W pixels in white on black or in
green over the vessel map. [Cross-recording correspondence](arterial-pairs.md)
requires a reviewed map for each class.

## Blood-volume rate

BVR uses the effective pitch in `/ImageFeatures/PixelPitchImage_m` for vessel
dimensions. By default, `bvr_vessel_size_correction` is false and all BVR
methods compute `Q = v * pi * diameter_mm^2 / 4` in mm³/s. Setting it to true
divides the velocity by `sqrt(diameter_mm / 0.08)` before computing flow.
The fixed 0.08 mm reference was chosen as a provisional median vessel diameter.
Total masked-edge BVR aggregates the selected model's values.

Each published velocity workflow group records the BVR correction setting in
`vessel_size_correction` as `disabled` or `sqrt_diameter_over_0.08_mm`.
When a scalar image pitch is available, `pixel_pitch_source` identifies the
resolved calibration source and `pixel_pitch_m` stores its value in metres.

## Output and serialization

Article figures use 11 pt typography and 0.4 pt borders. Diagnostic figures
keep their existing typography. Velocity and BVR cardiac-phase article
figures show the temporal mean of the displayed median beat as a dashed gray
line when finite phases are available.

`EyeFlowOutputPaths.active()` in `schema/eyeflow_output.py` owns current HDF5
paths. The primary file is `h5/<stem>_EF.h5` under `<stem>_EF/`. Major roots are
`/ProcessingMoments`, `/ProcessingBandRatio`, `/ProcessingSpectrograms`,
`/ProcessingWidth`, `/ImageFeatures`, and `/Meta`. Application versions are
stored as scalar JSON at `/Meta/AppVersions`. Every artifact basename starts
with `<stem>_`; the shared naming helper applies this once. Type directories
(`png`, `gif`, `eps`, `avi`, `mp4`, `pdf`, `html`) are created when used. Reports and figures
are selected by their producing pipelines; use their code for current page
layout and artifact lists.
Every run image under `png/` has a matching file under `eps/` with the same
relative path and basename. Figure pairs share one layout and crop. Raster
images such as masks retain their native pixel grid in EPS.
Every run image under `png/` has a matching file under `eps/` with the same
relative path and basename. Figure pairs share one layout and crop. Raster
images such as masks retain their native pixel grid in EPS.
Workflow-specific PNG, EPS, and GIF filenames include `_moments` or
`_bandratio` before the extension. Neighborhood overlays append the
`_bandratio` before the extension. Neighborhood overlays append the
vessel name after the workflow.

The `temporal_aggregations` pipeline is enabled by default and writes three
PNGs per HoloDoppler image video under `png/temporal_aggregations/<dataset>/`.
Filenames are
`<stem>_temporal_avg.png`, `<stem>_temporal_std.png`, and
`<stem>_temporal_entropy.png`. Moment and frequency-band images are grayscale.
Color and directional Doppler images are RGB. Legacy moment aliases resolve
to the canonical dataset folder. Spectral datasets are excluded.

The average and sample standard deviation follow the display export in
[HoloDoppler MATLAB](https://github.com/DigitalHolography/HoloDopplerMatlab/blob/3e5b8d4c25e396e44b5d5e14472225fcf78f9117/src/export/generate_video.m).
EyeFlow subtracts each frame's spatial mean per channel, then applies either
per-frame contrast stretching (moments 0–2, frequency bands, and color Doppler)
or a shared video scale (flat-field moments and directional Doppler). Invalid
display samples are zero. The standard deviation uses `N-1` for multiple frames
and is zero for one frame. Each aggregate is scaled to 8-bit, with one shared
scale across the channels of each RGB image. Images retain
the native `(y, x)` grid of the HDF5 video. Velocity overlays independently use
the raw flat-field mean.

Temporal entropy is an EyeFlow output. It uses `-sum(p * ln(p))` in nats, with
`p` equal to the finite source magnitudes normalized across frames at each
pixel. All-zero finite series have zero entropy.

The pipeline reads each video once in bounded, chunk-aligned frame batches.
It uses CuPy/CUDA when available and follows `EYEFLOW_COMPUTE_BACKEND` for
explicit CPU or CuPy selection.

Spatial-gradient profiles and metrics use
`/ProcessingWidth/SpatialGradient/<Moments|BandRatio>/<Profiles|Metrics>`.
Displacement products use `/ProcessingWidth/Displacement` with separate
`Map`, `Profiles`, and `Metrics` families. These names replace the former
workflow-root gradient paths; new writers and readers must use the active
schema instead of compatibility literals.

The `pdf_report` target produces only the moments velocity/BVR presentation.
It automatically requests mask-derived geometry and BVR, but not optional
spatial-gradient edges. The two-page PDF is written to
`pdf/<stem>.pdf`; the independently generated, self-contained HTML flow is
written to `html/<stem>.html`. Report-native
graphs use matching PNG/EPS artifact pairs. The report pipeline does not own
spectral or displacement/spatial-gradient reports.

Common array contracts are `(frame, y, x)` for HD/velocity, `(y, x)` for
native masks, `(x, y)` for published 2-D maps, `(time, beat, branch, radius)`
for per-beat segments, and `(x, time, beat, branch, radius)` for transverse
profiles before fitting. Beat and frame indexes are zero-based unless the
dataset says otherwise. Each dataset's `dimDesc`, `unit`, and provenance are
part of the contract. [Velocity-profile analysis](velocity_profile_analysis.md)
documents the weighted quadratic fit and its outputs.

`PipelineH5Output` is the pipeline-facing HDF5 API. Writers replace target
datasets, downcast floating and complex payloads to 32-bit, preserve integers,
and store booleans as `uint8`. Numeric arrays of at least 4 KiB use gzip level
9 with shuffle by default; explicit storage options override that choice.
Some profile/map outputs use sparse NaN chunks or virtual datasets without
changing their published dense values. `copy_hd_passthrough` controls optional
HD registration/Zernike copies; the default is false.

The root records sources, selections, order, and status. Workflow groups carry
method-specific summary attributes; dataset-specific axes, units, and
calibration remain local or inherit through the schema provenance policy.
Consumers should use `schema.provenance.read_dataset_attrs()` or
`PipelineH5Output.read_attrs()` for effective attributes. Raw HDF5
`dataset.attrs` may omit inherited values. Run-local `ctx.state` carries
transient products only; stable results belong in HDF5 and state consumers
require declared DAG dependencies.
