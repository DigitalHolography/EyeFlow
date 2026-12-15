"""Write JSON and UTF-8 text sidecars owned by EyeFlow."""

import json
from pathlib import Path
from typing import Mapping


def write_json_file(path: str | Path, values: Mapping[str, object]) -> Path:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(values, indent=2, ensure_ascii=False), encoding="utf-8")
    return target


def write_text_file(path: str | Path, content: str, *, append: bool = False) -> Path:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("a" if append else "w", encoding="utf-8") as stream:
        stream.write(content)
    return target
