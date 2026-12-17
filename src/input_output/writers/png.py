"""Write figure artifacts for EyeFlow runs."""

from pathlib import Path

import numpy as np
from skimage.io import imsave

from .artifact_names import (
    acquisition_stem, labeled_artifact_path, prefixed_artifact_path,
    writer_artifact_path,
)
from .deferred import defer_write

REPORT_IMAGES_STATE = "report_image_paths"
ReportImagePaths = dict[tuple[str, str], Path]


class FigureArtifactWriter:
    """Write stem-prefixed figure and image artifacts for one output namespace."""

    def __init__(self, output, stem: str | None = None) -> None:
        self.output = output
        self.stem = str(stem) if stem else acquisition_stem(output)
        self.acquisition_stem = acquisition_stem(output, Path(self.stem).name)
        self.artifacts: ReportImagePaths = {}

    def register_artifact(self, kind: str, vessel: str, path: Path) -> None:
        """Record the actual PNG path for downstream report assembly."""
        self.artifacts[(kind, vessel)] = Path(path)

    def path(self, suffix: str, *, subfolder: str | None = None) -> Path:
        return writer_artifact_path(
            self.output, _png_output_type(), suffix, label=self.stem, subfolder=subfolder
        )

    def save_image(self, image, suffix: str) -> Path:
        filename = str(labeled_artifact_path(suffix, self.acquisition_stem, self.stem))
        return self.output.write_png(image, filename)

    def save_figure(
        self,
        fig,
        suffix: str,
        *,
        dpi: int = 150,
        bbox_inches="tight",
        subfolder: str | None = None,
    ) -> Path:
        return self.save_figure_pair(
            fig, suffix, dpi=dpi, bbox_inches=bbox_inches, subfolder=subfolder,
        )[0]

    def save_figure_pair(
        self,
        fig,
        suffix: str,
        *,
        dpi: int = 150,
        bbox_inches="tight",
        subfolder: str | None = None,
    ) -> list[Path]:
        """Save one figure as PNG and EPS with the diagnostic crop policy."""

        from .article import save_article_figure_pair

        name = Path(subfolder) / suffix if subfolder else Path(suffix)
        return save_article_figure_pair(
            self.output, fig, name, stem=self.stem, dpi=dpi, bbox_inches=bbox_inches,
        )

    def save_image_pair(self, image: np.ndarray, suffix: str) -> list[Path]:
        """Save the same pixels in matching PNG and EPS folders."""
        filename = labeled_artifact_path(suffix, self.acquisition_stem, self.stem)
        return save_raster_pair(self.output, image, filename)


def save_raster_pair(output, image: np.ndarray, filename: str | Path) -> list[Path]:
    from input_output.output_manager import OutputType

    paths = [
        output.path_for(OutputType.PNG, str(filename)),
        output.path_for(OutputType.EPS, str(Path(filename).with_suffix(".eps"))),
    ]
    if not defer_write("array", np.asarray(image), paths):
        render_raster_images(paths, image)
    return paths


def write_png_file(path: str | Path, image, *, stem: str | None = None) -> Path:
    target = prefixed_artifact_path(path, stem) if stem is not None else Path(path)
    if not defer_write("array", np.asarray(image), [target]):
        render_raster_images([target], image)
    return target


def render_raster_images(paths: list[Path], image: np.ndarray) -> None:
    """Normalize once and embed native-resolution pixels without a colormap."""
    from PIL import Image

    pixels = _uint8_image(image)
    for target in paths:
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.suffix.lower() == ".eps":
            raster = Image.fromarray(pixels)
            if "A" in raster.getbands():
                background = Image.new("RGB", raster.size, "white")
                background.paste(raster, mask=raster.getchannel("A"))
                raster = background
            raster.save(target, format="EPS")
        else:
            imsave(target, pixels, check_contrast=False)


def write_cv_png_file(path: str | Path, image) -> Path:
    """Write OpenCV diagnostic images with their existing channel and byte policy."""
    import cv2

    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    from input_output.artifact_ownership import register_artifact_path

    register_artifact_path(target, writing=True)
    if not cv2.imwrite(str(target), image):
        raise OSError(f"Could not write PNG image: {target}")
    return target


def _uint8_image(image) -> np.ndarray:
    array = np.asarray(image)
    if array.dtype == np.uint8:
        return array
    if array.dtype == bool:
        return array.astype(np.uint8) * 255
    if np.issubdtype(array.dtype, np.floating):
        return _normalize_float(array)
    clipped = np.clip(array, 0, 255)
    return clipped.astype(np.uint8, copy=False)


def _normalize_float(array: np.ndarray) -> np.ndarray:
    finite = np.isfinite(array)
    if not np.any(finite):
        return np.zeros(array.shape, dtype=np.uint8)
    values = array[finite]
    min_value = np.min(values)
    span = np.max(values) - min_value
    if span <= 0:
        return np.where(finite, 255, 0).astype(np.uint8)
    scaled = np.zeros(array.shape, dtype=np.float32)
    scaled[finite] = (array[finite] - min_value) / span
    return np.rint(scaled * 255).astype(np.uint8)


# Backward-compatible name for callers that only use the PNG methods.
PngArtifactWriter = FigureArtifactWriter


def _close_figure(fig) -> None:
    import matplotlib.pyplot as plt

    plt.close(fig)


def _png_output_type():
    from input_output.output_manager import OutputType

    return OutputType.PNG
