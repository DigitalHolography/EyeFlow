# Pair arterial or venous segments at rest and after squats

Generate the [six channels](arterial-channels.md) for each recording.
For four volunteers this requires eight distinct EyeFlow HDF5 files.
The exporter reads each file without modifying it.

## Choose a vessel class

Use one manifest and one output file per vessel class. Set the top-level
`vessel` field to `"artery"` or `"vein"`. Omitting the field selects
`"artery"` for compatibility with earlier manifests. Both exports can use
the same recordings. Review the two sets of matches independently because
arteries and veins have different branch and radius grids.

Look in each recording under the following HDF5 groups. Replace `<vessel>`
with `Artery` or `Vein`.

| Measurements | Recording group |
|---|---|
| `sigma`, `sigma_bkg`, `sigma_W` | `/ProcessingMoments/Velocity/PerBeat/Segments/Raw/<vessel>` |
| `R`, `R_bkg`, `R_W` | `/ProcessingBandRatio/Velocity/PerBeat/Segments/Raw/<vessel>` |

The exporter checks that the two groups agree on beat timing, spectral
settings, segment coordinates and mask support. It also checks the vessel
mask references. If both arterial groups are absent, it can read older
arterial recordings from `/Processing/ArterialChannels`. Vein exports require
both vein groups. The pairing tool accepts the earlier inner-strip names on
input and always writes the wall channels as `sigma_W` and `R_W`.

## Review the correspondence

For each volunteer, verify the subject, eye, field of view and condition. Follow
the same vessel between branch points on both images. Use the segment centers
(`segment_center_x_px`, `segment_center_y_px`, lower-left image origin) and
`valid_segments` in the selected vessel group to identify the two native
indices for each location. Branch numbering and the radius grid can change
between recordings. Omit uncertain locations.

Save a JSON manifest with one entry per volunteer. The example uses synthetic
indices for one volunteer. Each row gives the zero-based **B1 branch, B1
radius, post-squat branch, post-squat radius** in that order. The first row
maps post-squat segment (2, 0) to B1 segment (0, 1).

```json
{
  "vessel": "artery",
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

From the EyeFlow source tree, run the command for each reviewed manifest.

```sh
PYTHONPATH=src python -m input_output.arterial_pairs arteries.json paired-arteries.h5
PYTHONPATH=src python -m input_output.arterial_pairs veins.json paired-veins.h5
```

With EyeFlow installed, omit `PYTHONPATH=src`. Choose a new destination outside
EyeFlow run directories. An invalid pair stops the whole export. Existing files
are never replaced. Windows uses a rename to publish the completed file. On
Linux and macOS, if a network share lacks hard links, write locally and copy
the finished HDF5 to the share. Sources can stay on the network.

Each pair requires matching spectral sampling rates, FFT sizes, band limits,
wall radii, reference edges and background dilation radii. The default wall
radius is 1 px and the background dilation is 2 px. The exporter accepts
two older recordings with matching wall radii and rejects a pair that
mixes 1 px and 2 px walls. Re-export both conditions together when moving
from an earlier build that omitted the `reference_edge` attribute.
When EyeFlow records pipeline status, the `arterial_channels` pipeline
must have succeeded.

## Read the paired signals

The root attribute `vessel` identifies the selected class. The root
`schema` is `eyeflow_arterial_pairs_v1` for arteries or
`eyeflow_venous_pairs_v1` for veins. Each paired file brings the six
raw per-beat segment measurements together in each condition.
Continuous, global, filtered and band-limited waveforms remain in the
individual acquisition files.

Under `subjects/S01`, the shared `branch_ids` and `radius_ids` use the B1 grid.
`matched_segments[k,r]` marks the reviewed locations and `matches` preserves
the index table. Both `B1` and `post_squat` hold `sigma`, `sigma_bkg`, `sigma_W`
in kHz and dimensionless `R`, `R_bkg`, `R_W`. All six arrays have axes
`(t,b,k,r)`. Unmatched locations are NaN in both conditions. A matched
location can still have missing samples, which remain NaN.

Inspect the [inner-strip mask](arterial-channels.md) under
`subjects/S01/B1/wall_mask` and `subjects/S01/post_squat/wall_mask`.
Each binary mask marks both inner strips wherever both sides contributed to
the recording, including locations outside the reviewed matches. One-sided
segments contribute no pixels. Each recording retains its own lower-left
`(x,y)` grid. Older recordings without this mask remain usable.

For example, read all beats at the first reviewed B1 location.

```python
import h5py

with h5py.File("paired-arteries.h5", "r") as file:
    assert file.attrs["vessel"] == "artery"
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
centers.

The [segment quality measurements](arterial-channels.md#segment-geometry) under
`subjects/S01/B1/source_grid` and `subjects/S01/post_squat/source_grid` are
`vessel_width_px` (px), `wall_area_fraction` (dimensionless) and
`core_area_px2` (px²). Each uses its recording's native `(k,r)` grid.
Use the first two columns of `matches` for B1 and the last two for post-squat.
Older files may lack these measurements. The exporter copies only the
available measurements and checks that the two methods agree within each
recording.

Keep the reviewed manifest with the result. Its SHA-256 digest is stored in
the root attribute `manifest_sha256`.
