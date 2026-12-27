"""Reviewed segment assignments and paired HDF5 layout."""

from __future__ import annotations

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field

from .arterial_inputs import BAND_LIMITS_HZ, SEGMENT_QC_UNITS, WALL_MASK

Vessel = Literal["artery", "vein"]
SegmentIndex = Annotated[int, Field(ge=0, le=2**63 - 1)]
Match = tuple[SegmentIndex, SegmentIndex, SegmentIndex, SegmentIndex]


class ReviewedPair(BaseModel):
    """Match rows contain native B1 (k,r) and post-squat (k,r) indices."""

    model_config = ConfigDict(strict=True, extra="forbid")

    subject_id: str = Field(pattern=r"^[A-Za-z0-9][A-Za-z0-9_-]*$")
    B1: str = Field(min_length=1)
    post_squat: str = Field(min_length=1)
    reviewed: bool
    matches: list[Match] = Field(min_length=1)


class PairManifest(BaseModel):
    model_config = ConfigDict(strict=True, extra="forbid")

    vessel: Vessel = "artery"
    subjects: list[ReviewedPair] = Field(min_length=1)


PAIR_SCHEMA = "eyeflow_arterial_pairs_v1"
VENOUS_PAIR_SCHEMA = "eyeflow_venous_pairs_v1"
LEGACY_ARTERIAL_ROOT = "Processing/ArterialChannels"
# Only for reading the wall measurements from early inner-strip recordings.
LEGACY_WALL_CHANNELS = {f"{prefix}_W": f"{prefix}_I" for prefix in ("sigma", "R")}
SUBJECTS = "subjects"
CONDITIONS = ("B1", "post_squat")
MATCHES = "matches"
MATCH_COLUMNS = ("B1_k", "B1_r", "post_squat_k", "post_squat_r")
MATCHED = "matched_segments"
GRID_IDS = ("branch_ids", "radius_ids")
VALID = "valid_segments"
SOURCE_GRID = "source_grid"
BRANCH_LABELS = "native_branch_labels"
SEGMENT_FIELDS = (
    "segment_center_x_px", "segment_center_y_px", "lumen_pixel_count",
    "wall_left_pixel_count", "wall_right_pixel_count",
    "wall_left_area_px2", "wall_right_area_px2", *SEGMENT_QC_UNITS,
)
PHASE = "t"
DURATIONS = "beat_duration_s"
WALL_RADIUS = "wall_radius_px"
BACKGROUND = "background_dilation_px"
SPECTRAL_RATE = "spectral_rate_hz"
FFT_SIZE = "fft_size"
FRAME_INTERVAL = "frame_interval_s"
SHARED_CALIBRATION = (WALL_RADIUS, BACKGROUND, SPECTRAL_RATE, FFT_SIZE)
BEAT_FIELDS = ("beat_start_frame", "beat_stop_frame", "suspected_missed_beat")
METADATA = (
    PHASE, DURATIONS, *BAND_LIMITS_HZ, *SHARED_CALIBRATION, *BEAT_FIELDS, FRAME_INTERVAL,
)

# Only the three signals differ between the moment and band-ratio groups.
SHARED_FIELDS = (
    *METADATA, *GRID_IDS, VALID, BRANCH_LABELS, *SEGMENT_FIELDS, WALL_MASK,
    "lumen_mask", "wall_left_mask", "wall_right_mask", "wall_coverage",
)
