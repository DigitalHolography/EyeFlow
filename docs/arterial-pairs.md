# Pair arterial segments at rest and after squats

First generate the [six arterial channels](arterial-channels.md) for each recording.
For four volunteers this requires eight distinct EyeFlow HDF5 files. The exporter
reads these files and writes a new, self-contained HDF5. It leaves them unchanged.

## Review the correspondence

For each volunteer, verify the subject, eye, field of view and condition. Follow
the same artery between branch points on both images. Use the segment centers
(`segment_center_x_px`, `segment_center_y_px`, lower-left image origin) and
`valid_segments` in `Processing/ArterialChannels` to identify the two native
indices for each location. Branch numbering and the radius grid can change
between recordings. Omit uncertain locations.

Save a JSON manifest with one entry per volunteer. The example uses synthetic
indices for one volunteer. Each row gives the zero-based **B1 branch, B1
radius, post-squat branch, post-squat radius** in that order. The first row
maps post-squat segment (2, 0) to B1 segment (0, 1).

```json
{
  "subjects": [
    {
      "subject_id": "S01",
      "B1": "S01/rest_EF.h5",
      "post_squat": "S01/after_EF.h5",
      "reviewed": true,
      "matches": [[0, 1, 2, 0], [1, 2, 0, 1]]
    }
  ]
}
```

Set `reviewed` to true only after checking every row. The exporter checks
one-to-one assignments, valid native supports, axes, units and pulse timing.
Anatomical identity and condition labels depend on your review. Even identical
indices need an explicit assignment. Use unique pseudonyms for subjects and
source filenames. Relative paths start at the manifest directory.

From the EyeFlow source tree, run

```sh
PYTHONPATH=src python -m input_output.arterial_pairs reviewed.json paired.h5
```

With EyeFlow installed, omit `PYTHONPATH=src`. Choose a new destination outside
EyeFlow run directories. An invalid pair stops the whole export. Existing files
are never replaced. Windows uses a rename to publish the completed file. On
Linux and macOS, if a network share lacks hard links, write locally and copy
the finished HDF5 to the share. Sources can stay on the network.

Each pair requires matching spectral sampling rates, FFT sizes, band limits,
wall radii, reference edges and background dilation radii. Re-export both
conditions together when moving from an earlier build that omitted the
`reference_edge` attribute. When EyeFlow records pipeline status, the
arterial channels pipeline must have succeeded.

## Read the paired signals

Under `subjects/S01`, the shared `branch_ids` and `radius_ids` use the B1 grid.
`matched_segments[k,r]` marks the reviewed locations and `matches` preserves
the index table. Both `B1` and `post_squat` hold `sigma`, `sigma_bkg`, `sigma_I`
in kHz and dimensionless `R`, `R_bkg`, `R_I`. All six arrays have axes
`(t,b,k,r)`. Unmatched locations are NaN in both conditions. A matched
location can still have missing samples, which remain NaN.

Inspect the [inner-strip overlay](arterial-channels.md) under
`subjects/S01/B1/wall_qc_rgb` and `subjects/S01/post_squat/wall_qc_rgb`.
Each image shows all sampled inner strips for that recording, including
locations outside the reviewed matches. The RGB images use the native
`(y,x,rgb)` raster with an upper-left origin and may differ in size. If an
older recording lacks the image, its paired condition will omit it.

For example, read all beats at the first reviewed B1 location.

```python
import h5py

with h5py.File("paired.h5", "r") as file:
    pair = file["subjects/S01"]
    k, r = pair["matches"][0, :2]
    rest = pair["B1/R"][:, :, k, r]
    after = pair["post_squat/R"][:, :, k, r]
```

Both signals use pulse phase `t = j/97` for `j = 0…96`. The beat axis `b`
is independent in each condition. Keep each recording's `beat_duration_s`
with its waveforms. The exporter does not pair beats by number or average
them. Each condition retains the source filename, calibration, timing metadata
and `source_grid` with its original branch labels, indices, support counts and
centers. Look up post-squat support using the last two columns of `matches`.
Keep the reviewed manifest with the result. Its SHA-256 digest is stored in
the root attribute `manifest_sha256`.
