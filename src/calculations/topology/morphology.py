"""Disk morphology for native retinal vessel masks."""

import numpy as np
from scipy import ndimage as ndi


DEFAULT_BACKGROUND_MASK_RADIUS_PX = 2


def dilate_background_mask(vessel_mask: np.ndarray, radius: int) -> np.ndarray:
    """Expand the vessel support to the outer background footprint."""
    return ndi.binary_dilation(vessel_mask, structure=_disk_footprint(radius))


def erode_background_mask(vessel_mask: np.ndarray, radius: int) -> np.ndarray:
    """Inset the vessel support, treating pixels beyond the image as background."""
    return ndi.binary_erosion(vessel_mask, structure=_disk_footprint(radius))


def _disk_footprint(radius: int) -> np.ndarray:
    try:
        from skimage.morphology import disk
    except ModuleNotFoundError as exc:
        raise ImportError("Retinal velocity estimation requires scikit-image.") from exc
    return disk(radius)
