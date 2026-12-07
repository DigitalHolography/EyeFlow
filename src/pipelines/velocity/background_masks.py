"""Shared reconstruction footprints for retinal velocity background maps."""

import numpy as np
from scipy import ndimage as ndi


def dilate_background_mask(vessel_mask: np.ndarray, radius: int) -> np.ndarray:
    """Expand the vessel support to the outer background footprint."""
    return ndi.binary_dilation(vessel_mask, structure=_disk_footprint(radius))


def erode_background_mask(outer_mask: np.ndarray, radius: int) -> np.ndarray:
    """Inset the outer footprint while preserving coverage at the image edge."""
    return ndi.binary_erosion(outer_mask, structure=_disk_footprint(radius), border_value=1)


def _disk_footprint(radius: int) -> np.ndarray:
    try:
        from skimage.morphology import disk
    except ModuleNotFoundError as exc:
        raise ImportError("Retinal velocity estimation requires scikit-image.") from exc
    return disk(radius)
