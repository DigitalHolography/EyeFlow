# Continuous and beat-resolved channels for arteries and veins

Select `arterial_channels` in the pipeline library to write six spectral
measurements for each vessel class. This optional target keeps its existing
name so saved pipeline selections work. EyeFlow resolves the topology and
velocity dependencies automatically.

## Find a signal in the acquisition HDF5

Every signal in `<stem>_EF.h5` follows this case-sensitive path.

```text
/<method>/Velocity/<period>/<scope>/<variant>/<vessel>/<channel>
```

| Method | Channels | Unit |
|---|---|---|
| `ProcessingMoments` | `sigma`, `sigma_W`, `sigma_bkg` | kHz |
| `ProcessingBandRatio` | `R`, `R_W`, `R_bkg` | dimensionless |

The suffix `_W` means Wall. Both wall channels sample a one-pixel strip
just inside each side of the original vessel mask.

Choose `Artery` or `Vein` for the vessel. Both use the same arterial beat
boundaries and durations. Each has its own branch and radius grid. EyeFlow
writes all six variants below at both scopes, giving 144 float32 signal arrays
when both vessel classes have sampled segments.

| Period | Variant | `Global` axes | `Segments` axes |
|---|---|---|---|
| `Continuous` | `Raw` | `(frame,)` | `(frame,k,r)` |
| `Continuous` | `Filtered` | `(frame,)` | `(frame,k,r)` |
| `PerBeat` | `Raw` | `(b,t)` | `(t,b,k,r)` |
| `PerBeat` | `Filtered` | `(b,t)` | `(t,b,k,r)` |
| `PerBeat` | `Raw/BandLimited` | `(b,t)` | `(t,b,k,r)` |
| `PerBeat` | `Filtered/BandLimited` | `(b,t)` | `(t,b,k,r)` |

For example, the following paths select a continuous venous ratio, an
arterial waveform at each segment, and a filtered and band-limited global
venous waveform.

```text
/ProcessingBandRatio/Velocity/Continuous/Global/Raw/Vein/R
/ProcessingMoments/Velocity/PerBeat/Segments/Raw/Artery/sigma_W
/ProcessingMoments/Velocity/PerBeat/Global/Filtered/BandLimited/Vein/sigma_bkg
```

Each `PerBeat/Segments/Raw/<vessel>` group holds the sampling masks, grid,
phase vector `t` and beat durations for the same vessel and method. The
`sampling_group` attribute on the other representations points there.
Derived signals also record the input signal in `source_path` where applicable.

The target writes both method families even when only one calibrated velocity
method is selected. Check `execution_variants_completed` for the velocity methods
that finished. The existing `ArterySignal` and `VeinSignal` datasets keep
their mm/s calibration and their own phase grid. Use each spectral channel's
`unit`, `quantity` and `source_paths`. With `bandratio` alone, the velocity
reader must also recognize a usable band pair.

When an optic-disc fallback disables venous measurements or no vein segments
are sampled, EyeFlow logs the reason and omits the `Vein` channels. It still
excludes both vessel masks when estimating the background.

## Run the export

Use motion-registered HoloDoppler (HD) volumes with matching DopplerView (DV)
segmentation. Check that each vessel overlay follows its lumen throughout
each recording. Use the same eye, exposure, field and reconstruction settings
for both conditions. For the 37 kHz protocol, check the 24 µs exposure and the
256-sample FFT against the acquisition log. EyeFlow records the spectral grid.
It cannot verify exposure or identical anatomy from array shapes.

Configure HD to save the four power videos below. Example HD parameters in Hz
for a 37 kHz acquisition are

```json
{
  "sampling_freq": 37000,
  "batch_size": 256,
  "low_freq": 6000,
  "high_freq": 18300,
  "frequency_bands": [[3000, 9000], [9000, 18000]]
}
```

- Save `moment0` and `moment2` for 6–18.3 kHz. If the primary moments use
  another range, also save `moment0_range_i_6000_18300` and
  `moment2_range_i_6000_18300` with the same index `i`. The primary moments
  still provide beat timing. A recording containing only 6–18 kHz moments
  requires re-rendering from the original data.
- Save the two mean PSD videos `band_i_3000_9000` and `band_j_9000_18000`.
  Extra bands are allowed. The exporter looks up the exact limits independent
  of the band order and ignores precomputed pixel ratios.
- All four videos and the timing moments must have the same `(frame,y,x)`
  shape. Timing uses `batch_stride / sampling_freq` seconds per output frame.
  Spectral calibration uses the effective sampling rate after `skip_every`
  and the active FFT length (`welch_batch_size` when Welch is enabled).
  The absolute frequency windows in kHz are 6 ≤ |f| ≤ 18.3 for moments,
  3 ≤ |f| < 9 for low power and 9 ≤ |f| ≤ 18 for high power. HD excludes
  upper edges. EyeFlow rejects a grid with a bin exactly at 18 or 18.3 kHz
  because those bins cannot be recovered from the integrated videos.
  The 37 kHz, 256-sample grid has neither collision.

For a batch, list one acquisition path per line in `acquisitions.txt`.
Use a fresh output directory because an EyeFlow run replaces its previous
output directory. GUI and CLI runs check spectral settings and dataset headers
for the whole batch before starting this export.

```sh
printf 'arterial_channels\n' > channels.txt
eyeflow-cli --data acquisitions.txt --pipelines channels.txt --output new_results
```

To align segments across B1 and post-squat acquisitions, follow the
[reviewed pairing workflow](arterial-pairs.md). Branch and radius indices are
local to a recording until the correspondence has been reviewed. Review arteries
and veins independently and use a separate manifest for each.

## How to read the measurements

The indices `t`, `b`, `k` and `r` denote cardiac phase, beat, branch and radial
position. One `(k,r)` selects a segment. Global waveforms follow EyeFlow's
beat-first convention. For example, `global_signal[0, :]` and
`segment_signal[:, 0, k, r]` give the same beat at the two scopes.

For each vessel class, Global pools the union of all sampled segment lumens
for RV and BKG and the union of sampled bilateral strips for W. A pixel
shared by multiple segments contributes once. EyeFlow averages **powers**
over the union before taking any square root or ratio. RV uses equal pixel weights.
For W, each power mean is the sum of power times fractional strip coverage
divided by the sum of those coverages across both walls. F is the full-field
mean of M0, shared by all segments and all three spectral widths.
L and H are the native low and high mean PSDs. The subscript BKG denotes
local power interpolation.

| Dataset | Raw measurement | Unit |
|---|---|---|
| `sigma` | √(mean_RV(M2) / F) / 1000 | kHz |
| `sigma_bkg` | √(mean_RV(M2_BKG) / F) / 1000 | kHz |
| `sigma_W` | √(mean_W(M2) / F) / 1000 | kHz |
| `R` | mean_RV(H) / mean_RV(L) | 1 |
| `R_bkg` | mean_RV(H_BKG) / mean_RV(L_BKG) | 1 |
| `R_W` | mean_W(H) / mean_W(L) | 1 |

HD M2 uses squared Hz. Division by 1000 converts the resulting width to kHz.
All representations keep the same units. No velocity gain, background
subtraction or beat averaging is applied.

### Processing order

1. **Continuous Raw** computes the six measurements for every native frame,
   including partial beats at the start and end.
2. **PerBeat Raw** linearly interpolates the mean powers and F to 97 phases
   per beat before taking roots or ratios. This preserves the original
   unsmoothed segment measurements and the same rule applies to Global.
3. **Continuous Filtered** applies EyeFlow's fourth-order, zero-phase 15 Hz
   Butterworth low-pass to each completed continuous channel independently.
   As in EyeFlow's velocity filter, the normalized cutoff is capped at 0.99
   of Nyquist and signals of 12 frames or fewer pass through unchanged.
4. **PerBeat Filtered** samples that filtered channel linearly at the same
   97 phases. Both beat representations exclude the next beat's first sample.
5. **BandLimited** reconstructs each raw or filtered beat independently
   from its own 97 phases using the velocity magnitude convention. EyeFlow
   retains DC, doubles the selected positive Fourier coefficients, zeroes the
   others and takes the magnitude of the inverse FFT. The setting
   `band_limited_harmonics` defaults to 12 beyond DC and is capped at 48
   on this grid. Magnitude reconstruction can change the mean. Use Raw for
   unmodified levels and peak comparisons.

### Sampling regions

- **RV** covers the lumen pixels of a branch in its full radial annulus.
- **W (Wall)** samples the **first pixel inside each wall**, starting at
  the original DopplerView mask edge (`/segmentation/Retina/artery_mask` or
  `/segmentation/Retina/vein_mask`).
  EyeFlow erodes that mask inward by one pixel before applying branch labels
  or annular cuts. Along a horizontal or vertical vessel, one row or column
  contributes on each side. On oblique or curved walls EyeFlow estimates
  the area inside the strip by testing a disk at 10 × 10 subpixel centers.
  All powers remain on their native grid.
- Branch watershed removes the outer pixel layer from RV. For W and its
  geometry checks, an unlabeled vessel edge pixel can contribute when
  the neighboring labels identify a single branch. Each side must face an
  observed exterior and have a fully retained core of the same branch in
  the opposite direction.
  Both sides must contribute. The mask is fixed in HD coordinates. It
  assumes prior registration and does not track local pulsatile wall motion.
  Near-zero velocity in these strips remains a hypothesis.
- **BKG** fills each of M2, L and H separately with Telea interpolation
  (five-pixel radius), excluding arteries and veins dilated by two pixels
  and nonfinite samples. EyeFlow then takes the mean over the same RV pixels.

## Check the inner strips

Each `PerBeat/Segments/Raw/<vessel>` group contains `wall_mask`, a Boolean mask on the original
image grid. A pixel is 1 if it contributes to either inner strip of at least
one segment with support on both sides. All other pixels are 0. Overlapping
samples count once. Like other EyeFlow masks, it uses lower-left `(x,y)`
coordinates and stores 0 and 1 as uint8 with `original_class="bool"`.

The general `ImageFeatures/<Artery or Vein>/Mask/InnerNeighborhood` still
uses the two-pixel neighborhood radius and can include unsampled edges.
Use `wall_mask` to check the actual one-pixel W measurements.
The separate `wall_left_mask` and `wall_right_mask` retain evidence from
one-sided segments. Use `wall_coverage` for fractional areas before side selection.

For a visual check, open either PNG in the EF output directory. Replace
`<vessel>` with `artery` or `vein`.

- `png/masks/<stem>_sampled_inner_neighborhood_<vessel>.png` shows sampled
  pixels in white on black, at the original resolution.
- `png/<method>/<stem>_seg_map_bkg_inner_neighborhood_<method>_<vessel>.png`
  highlights the same pixels in green over the vessel map, using the
  outer-neighborhood display style. Each successful method (`moments` or
  `bandratio`) has its own background. Check that the strips follow both
  walls with visible lumen between them, especially at bends and branches.

For example, read the first beat of the venous inner reference with h5py.
The mask is converted to the orientation of the PNG.

```python
import h5py

with h5py.File("scan_EF.h5", "r") as f:
    vein = "Velocity/PerBeat/Segments/Raw/Vein"
    moments = f[f"ProcessingMoments/{vein}"]
    bands = f[f"ProcessingBandRatio/{vein}"]
    sigma_W = moments["sigma_W"][:, 0, :, :]
    R_W = bands["R_W"][:, 0, :, :]
    mask = moments["wall_mask"][()].T[::-1].astype(bool)
```

## Segment geometry

Both methods store the same three static arrays under
`/<method>/Velocity/PerBeat/Segments/Raw/<vessel>/`. Use `ProcessingMoments`
or `ProcessingBandRatio` for the method and `Artery` or `Vein` for the vessel.
Index each array by `(k,r)` in that vessel's branch and radius grid. An
empty lumen segment has NaN for all three.

| Dataset | Unit | Definition |
|---|---|---|
| `vessel_width_px` | px | Median distance between the two observed vessel edges, measured across the vessel through centerline pixels in the segment. |
| `wall_area_fraction` | 1 | Area of both sampled W strips, weighted by fractional pixel coverage, divided by the native segment area. NaN without bilateral support. |
| `core_area_px2` | px² | Area of the native segment that remains after the one-pixel erosion. Each pixel contributes one minus its `wall_coverage`. |

Width follows the transverse direction used for side selection. Each line
continues past annular cuts to the original mask edges. EyeFlow discards
lines that leave the image or cross an ambiguous branch boundary. Width is
NaN for fewer than two centerline pixels, an unresolved direction or no
complete line. This prevents a fallback angle at a vessel tip from turning
a length along the vessel into a width estimate. Width availability does
not change W sampling or the two area measurements.

The area measurements include the outer rim assigned unambiguously to
the branch. Dividing by `lumen_pixel_count` would omit that rim. Core area
is measured before side selection, so pixels rejected by the side checks
do not become core. For a straight five-pixel-wide vessel spanning ten
complete rows, width is 5 px, wall fraction is 2/5 and core area is 30 px².

Straight vessels aligned with the grid need at least three pixels across
for one full core pixel between the strips. With one or two pixels across,
the core disappears and the W channels remain NaN. At bends, branches and
oblique edges, check `valid_segments` directly. A positive fractional core
area alone does not establish bilateral support.

## Timing and quality checks

EyeFlow uses the steepest systolic upstroke of its primary arterial moment
velocity as an onset proxy. Timing uses its own 15 Hz low-pass filter.
Check the boundaries on a pulse trace, especially after exercise. The steepest
rise can follow the pulse foot. A venous fallback or a whole-record placeholder
cannot provide arterial timing. At least two arterial boundaries are required.

- `t` contains 97 samples at `j/97`, from zero through 96/97. Phase one
  is the start of the next beat. `beat_start_frame` and `beat_stop_frame`
  are zero-based consecutive upstroke indices. `beat_duration_s` is their
  difference times `frame_interval_s`. Partial end beats are omitted.
  An interval flagged by `suspected_missed_beat` keeps its position and
  duration with all per-beat signals set to NaN. Continuous data retain
  those native frames. A missing input to the continuous filter can invalidate
  that trace. A nonfinite phase sample invalidates harmonic reconstruction
  for that beat and trace. No values are imputed.
- Inspect `lumen_mask`, `wall_left_mask` and `wall_right_mask` in EyeFlow's
  lower-left `(x,y)` orientation. Each is the union across segments. Left and
  right refer to the rotated sampling frame. The corresponding
  `*_pixel_count` arrays and `segment_center_x_px`, `segment_center_y_px`
  use `(k,r)`. The centers are zero-based pixels. `native_branch_labels`
  records the topology labels for the zero-based `branch_ids`.
- `wall_radius_px` records the erosion radius and its `reference_edge`
  attribute identifies the DopplerView mask. The `wall_coverage` image
  gives fractional coverage before side selection. The `(k,r)` arrays
  `wall_left_area_px2` and `wall_right_area_px2` sum the selected fractions
  on each side. Pixel counts include every contributing pixel, even if it
  contributes only partly. The background dilation stays at two pixels.
- `valid_segments` indicates bilateral anatomical support. With one or both
  sides missing, the two inner channels remain NaN. Lumen and background
  samples can still be available. Check finite values separately for all six
  channels. Empty supports, invalid powers and nonpositive denominators yield
  NaN for the affected measurements.
