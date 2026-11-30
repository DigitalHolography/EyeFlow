"""Display range of the temporal median image used in velocity mosaics."""

from __future__ import annotations

import warnings

import numpy as np


# Both the map generator and AVI renderer use the first normalized beat.
SEGMENT_VIDEO_BEAT_INDEX = 0


def temporal_median_display_range(frames, *, axis: int, array_module=np):
    """Return the extrema of finite pixel medians, preserving NaN semantics."""
    xp = array_module
    if xp is np:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            image = np.nanmedian(frames, axis=axis)
        finite = image[np.isfinite(image)]
        return np.asarray(
            (np.min(finite, initial=np.inf), np.max(finite, initial=-np.inf)),
            dtype=image.dtype,
        )

    image = xp.nanmedian(frames, axis=axis)
    finite = xp.isfinite(image)
    return xp.stack((
        xp.min(xp.where(finite, image, xp.float32(xp.inf))),
        xp.max(xp.where(finite, image, xp.float32(-xp.inf))),
    ))
