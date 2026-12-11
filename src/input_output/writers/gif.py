"""Stream full GIF frames without keeping the animation in memory."""

from collections.abc import Callable, Iterator
from contextlib import contextmanager
from pathlib import Path

from PIL import GifImagePlugin, Image

from input_output.artifact_ownership import register_artifact_path


@contextmanager
def open_gif_frames(path: Path) -> Iterator[Callable[[Image.Image, int], None]]:
    """Yield a frame writer for an infinitely looping GIF with a fixed canvas."""
    path.parent.mkdir(parents=True, exist_ok=True)
    register_artifact_path(path, writing=True)
    with path.open("xb") as stream:
        canvas = None

        def append(frame: Image.Image, duration_ms: int) -> None:
            nonlocal canvas
            if duration_ms < 10 or duration_ms > 655_350 or duration_ms % 10:
                raise ValueError("GIF frame delays must fit in whole centiseconds.")
            if canvas is not None and frame.size != canvas:
                raise ValueError("All GIF frames must use the same canvas size.")
            indexed = frame.quantize(colors=256)
            first = canvas is None
            if first:
                canvas = indexed.size
                header, _ = GifImagePlugin.getheader(indexed, info={"loop": 0})
                stream.writelines(header)
            stream.writelines(GifImagePlugin.getdata(
                indexed, duration=duration_ms, include_color_table=not first,
            ))

        yield append
        if canvas is None:
            raise ValueError("A GIF must have at least one frame.")
        stream.write(b";")
