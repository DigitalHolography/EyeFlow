"""Immutable executable stage definitions. No runtime collaborators live here."""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from enum import Enum
from typing import TYPE_CHECKING

from data_manager.handles import FrozenMapping

if TYPE_CHECKING:
    from pipeline_engine.context import PipelineContext
    from pipeline_engine.stage_graph.planner import StagePlan


def _freeze(value: object) -> object:
    if isinstance(value, Mapping):
        return FrozenMapping({key: _freeze(item) for key, item in value.items()})
    if isinstance(value, (list, tuple)):
        return tuple(_freeze(item) for item in value)
    if isinstance(value, (set, frozenset)):
        return frozenset(_freeze(item) for item in value)
    if value is None or isinstance(value, (str, bytes, int, float, complex, bool)):
        return value
    raise TypeError("Graph metadata must contain immutable scalar/container values.")


@dataclass(frozen=True, slots=True)
class ProductSpec:
    id: str
    path: str | None = None
    attrs: Mapping[str, object] = field(default_factory=dict)
    pack: Callable | None = None
    validate: Callable | None = None
    optional: bool = False
    exposed: bool = False

    def __post_init__(self) -> None:
        object.__setattr__(self, "attrs", _freeze(self.attrs or {}))


class InputAccess(str, Enum):
    METADATA = "metadata"
    SMALL = "small_array"
    SEQUENTIAL = "sequential_slices"
    STREAM = "streaming_blocks"
    RANDOM = "random_slices"


@dataclass(frozen=True, slots=True)
class InputUse:
    """Scientific source demand, independent of its physical transport."""

    source: str
    access: InputAccess
    optional: bool = False
    when: str | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.source, str) or not self.source.startswith(("hd.", "dv.")) or len(self.source) < 4:
            raise ValueError("Input source must be an hd.<field> or dv.<field> semantic key")
        object.__setattr__(self, "access", InputAccess(self.access))
        if self.when not in (None, "doppler_moments", "frequency_bands"):
            raise ValueError(f"Unknown input workflow: {self.when}")


@dataclass(frozen=True, slots=True)
class StageSpec:
    id: str
    run: Callable[[PipelineContext], object]
    requires: tuple[str, ...] = ()
    products: tuple[ProductSpec, ...] = ()
    optional_requires: tuple[str, ...] = ()
    after: tuple[str, ...] = ()
    artifact: bool = False
    wait_for_artifacts: bool = False
    inputs: tuple[InputUse, ...] = ()
    artifact_stages: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        for key in ("requires", "products", "optional_requires", "after", "inputs", "artifact_stages"):
            object.__setattr__(self, key, tuple(getattr(self, key)))


@dataclass(frozen=True, slots=True)
class StageGraph:
    stages: tuple[StageSpec, ...]
    cleanup: Callable | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "stages", tuple(self.stages))

    def plan(self, *, external_products: Iterable[str] = ()) -> StagePlan:
        from pipeline_engine.stage_graph.planner import StageGraphPlanner

        return StageGraphPlanner().plan(self, external_products=external_products)
