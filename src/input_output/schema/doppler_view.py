"""DopplerView source adapter for segmentation and analysis settings."""

from __future__ import annotations

from functools import partial
from threading import Lock
from typing import TYPE_CHECKING

import numpy as np
from input_output.readers.nodes import is_dataset

from app_settings import UserSettings
from calculations.topology import OpticDisc
from .base import SourceFileLayout, TypedSource
from retinal_source_data import (
    CalibratedSegmentation, OpticDiscMeasurements, PixelPitch, RetinalSegmentation,
)

if TYPE_CHECKING:
    from input_output.readers.h5 import RawH5SourceReader

    from .holodoppler import HolodopplerSource

DV_CONFIG_DIR_NAME = "json"
DV_CONFIG_FILENAME = "DV_params.json"
DV_RETINAL_VESSEL_LOGITS_PATH = "segmentation/Retina/vessel_segmentation_logits"
DV_RETINAL_VESSEL_LOGITS_THRESHOLD = 0.1
DV_CHOROID_VESSEL_MASK_PATH = "segmentation/Choroid/vessel_mask"
DV_ARTERY_MASK_PATH = "segmentation/Retina/artery_mask"
DV_VEIN_MASK_PATH = "segmentation/Retina/vein_mask"
DV_VESSEL_MASK_PATH = "segmentation/Retina/vessel_mask"
DV_LABELED_VESSELS_PATH = "segmentation/Retina/labeled_vessels"
DV_EYE_LATERALITY_PATH = "laterality/eye_laterality"
DV_EYE_LATERALITY_CONFIDENCE_PATH = "laterality/eye_laterality_confidence"
DV_APP_VERSIONS_PATH = "app_versions"

DV_OPTIC_DISC_PATHS = {
    field: f"segmentation/OpticDisc/{field}"
    for field in ("mask", "center", "width", "height")
}
DV_VESSEL_INPUT_PATHS = (DV_ARTERY_MASK_PATH, DV_VEIN_MASK_PATH)
DV_OPTIONAL_INPUT_PATHS = (
    DV_LABELED_VESSELS_PATH, DV_RETINAL_VESSEL_LOGITS_PATH,
    DV_CHOROID_VESSEL_MASK_PATH, *DV_OPTIC_DISC_PATHS.values(),
)

DOPPLER_VIEW_LAYOUT = SourceFileLayout(
    label="DV",
    companion_suffix="DV",
    h5_folder_name="h5",
    h5_filename_template="{folder}.h5",
    config_dir_name=DV_CONFIG_DIR_NAME,
    config_filename=DV_CONFIG_FILENAME,
)


class DopplerViewSource(TypedSource):
    """Typed access to the DopplerView HDF5 file and sidecar config."""

    def __init__(
        self,
        reader: RawH5SourceReader,
        config: dict[str, object] | None = None,
        *,
        cache_small_arrays: bool = False,
    ) -> None:
        super().__init__(reader, config)
        self.array = partial(reader.array, cache=cache_small_arrays)
        self._calibrated: dict[
            tuple[HolodopplerSource, tuple[int, int], str], CalibratedSegmentation
        ] = {}
        self._calibration_lock = Lock()

    def calibrated_segmentation(
        self,
        hd: HolodopplerSource,
        image_shape: tuple[int, int],
    ) -> CalibratedSegmentation:
        """Cache calibrated geometry per HD source, image shape and pitch preference."""
        from input_output.readers.canonical import _read_aligned_measurements

        preference = UserSettings.current().pixel_pitch_source
        key = (hd, image_shape, preference)
        with self._calibration_lock:
            cached = self._calibrated.get(key)
            if cached is not None:
                return cached

            vessels, optic_disc, metadata = _read_aligned_measurements(self, image_shape)
            height_pixels = optic_disc.height if optic_disc is not None else None
            if preference == "optic_disc":
                pixel_pitch = PixelPitch.from_optic_disc_height(height_pixels) or hd.pixel_pitch()
            else:
                try:
                    pixel_pitch = hd.pixel_pitch()
                except KeyError:
                    pixel_pitch = PixelPitch.from_optic_disc_height(height_pixels)
                    if pixel_pitch is None:
                        raise
            if optic_disc is None:
                optic_disc = OpticDisc.centered_fallback(
                    image_shape, pixel_pitch_mm=pixel_pitch.isotropic_mm,
                )
            for mask in vars(vessels).values():
                if mask is not None:
                    mask.setflags(write=False)
            result = RetinalSegmentation(vessels=vessels, optic_disc=optic_disc), metadata, pixel_pitch
            self._calibrated[key] = result
            return result

    def retinal_mask(self, path: str, *, required: bool = False) -> np.ndarray | None:
        """Read one native retinal mask without choosing pipeline mask policy."""
        found = self._reader.get(path)
        if found is None:
            if required:
                raise KeyError(f"Missing DopplerView mask dataset at '{path}'.")
            return None
        if not is_dataset(found):
            raise ValueError(f"DopplerView mask path '{path}' is not a dataset.")
        return self.array(path)

    def retinal_artery_mask(self) -> np.ndarray:
        return self.array(DV_ARTERY_MASK_PATH, dtype=bool)

    def retinal_vein_mask(self) -> np.ndarray:
        return self.array(DV_VEIN_MASK_PATH, dtype=bool)

    def retinal_labeled_vessels(self) -> np.ndarray | None:
        return self.array(
            DV_LABELED_VESSELS_PATH,
            dtype=np.int32,
            default=None,
        )

    def retinal_vessel_mask(self) -> np.ndarray | None:
        """Return native (D0=y, D1=x) vessel support using raw logits > 0.1.

        Preserve row order: native Y is inverted relative to EF's published
        lower-left image frame. Shared input alignment handles legacy axis
        swaps; output serialization handles the Y flip and (x, y) ordering.
        """
        return self._binary_mask(DV_RETINAL_VESSEL_LOGITS_PATH, logits=True)

    def choroid_vessel_mask(self) -> np.ndarray | None:
        """Return binarized choroid support when exported by DopplerView."""
        return self._binary_mask(DV_CHOROID_VESSEL_MASK_PATH)

    def _binary_mask(self, path: str, *, logits: bool = False):
        value = self.array(path, default=None)
        if value is None:
            return None
        value = np.asarray(value)
        if value.ndim != 2:
            raise ValueError(f"DopplerView /{path} must be 2-D, got shape {value.shape}.")
        if value.dtype.kind not in "biuf":
            raise TypeError(f"DopplerView /{path} must contain real numeric or boolean values.")
        if not np.all(np.isfinite(value)):
            raise ValueError(f"DopplerView /{path} must contain finite values.")
        return value > DV_RETINAL_VESSEL_LOGITS_THRESHOLD if logits else value != 0

    def optic_disc_measurements(self) -> OpticDiscMeasurements:
        """Read DopplerView's optic-disc measurements in its native frame."""

        return OpticDiscMeasurements(**{
            field: self.array(path, dtype=None if field == "mask" else np.float32, default=None)
            for field, path in DV_OPTIC_DISC_PATHS.items()
        })

    def local_background_dist(self) -> int:
        settings = self._config.get("VelocityEstimation", {})
        return int(settings.get("LocalBackgroundDist", 2)) if isinstance(settings, dict) else 2

    INPUTS = {
        "vessels": lambda source: tuple(source._reader.get(path) for path in DV_VESSEL_INPUT_PATHS),
        "optional_segmentation": lambda source: tuple(
            source._reader.get(path) for path in DV_OPTIONAL_INPUT_PATHS
        ),
    }
