from __future__ import annotations

import inspect
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, TypeVar

from dependency_utils import find_missing_dependencies
from input_output.schema.output_payload import DatasetValue

if TYPE_CHECKING:
    from pipeline_engine.context import PipelineContext
    from pipeline_engine.stage_graph import StageGraph

_PipelineFunction = TypeVar(
    "_PipelineFunction",
    bound="Callable[[PipelineContext], StageGraph | ProcessResult | Mapping[str, Any] | None]",
)

# Metadata registry populated by coded pipeline modules when they are imported.
PIPELINE_REGISTRY: dict[str, PipelineDescriptor] = {}


@dataclass(frozen=True)
class PipelineOption:
    """One independently selectable part of a visible pipeline."""

    name: str
    label: str
    description: str = ""
    default_enabled: bool = True
    requires: tuple[str, ...] = ()
    dag_requires: tuple[str, ...] = ()


# Decorator to attach metadata to coded pipeline classes.
def registerPipeline(
    name: str,
    description: str = "",
    required_deps: list[str] | None = None,
    *,
    dag_requires: Iterable[str] | None = None,
    dag_produces: Iterable[str] | None = None,
    options: Iterable[PipelineOption | str] | None = None,
    visibility: str = "visible",
    default_selected: bool = False,
    produces_execution_variants: bool = False,
    auto_run_after: str | None = None,
    run_once: bool = False,
    wait_for_artifacts: bool = False,
    execution_mode: str = "coordinator",
    native_parallelism: bool = False,
    graph_factory: Callable[..., StageGraph] | None = None,
    product_requires: Iterable | None = None,
    process_state_keys: Iterable[str] | None = None,
):
    def decorator(cls):
        cls.name = name
        cls.description = description or getattr(cls, "description", "")
        cls.requires = list(required_deps or [])
        cls.dag_requires = _pipeline_keys(
            dag_requires if dag_requires is not None else getattr(cls, "dag_requires", ())
        )
        cls.dag_produces = _pipeline_keys(
            dag_produces if dag_produces is not None else getattr(cls, "dag_produces", ())
        )
        cls.options = _pipeline_options(
            options if options is not None else getattr(cls, "options", ())
        )
        cls.produces_execution_variants = bool(produces_execution_variants)
        cls.auto_run_after = auto_run_after
        cls.run_once = bool(run_once)
        cls.wait_for_artifacts = bool(wait_for_artifacts)

        missing = find_missing_dependencies(cls.requires)
        cls.missing_deps = missing
        cls.available = len(missing) == 0

        PIPELINE_REGISTRY[name] = PipelineDescriptor(
            name=name,
            description=cls.description,
            available=cls.available,
            input_slot=getattr(cls, "input_slot", "both"),
            requires=list(cls.requires),
            missing_deps=list(cls.missing_deps),
            dag_requires=tuple(cls.dag_requires),
            dag_produces=tuple(cls.dag_produces),
            options=tuple(cls.options),
            visibility=visibility,
            default_selected=bool(default_selected),
            produces_execution_variants=cls.produces_execution_variants,
            auto_run_after=auto_run_after,
            run_once=bool(run_once),
            wait_for_artifacts=bool(wait_for_artifacts),
            execution_mode=execution_mode,
            native_parallelism=bool(native_parallelism),
            graph_factory=graph_factory,
            product_requires=tuple(product_requires or ()),
            process_state_keys=_pipeline_keys(process_state_keys) if process_state_keys is not None else None,
            pipeline_factory=cls,
            source_path=_source_path(cls),
        )
        return cls

    return decorator


def pipeline(
    name: str,
    description: str = "",
    requires: list[str] | None = None,
    *,
    dag_requires: Iterable[str] | None = None,
    dag_produces: Iterable[str] | None = None,
    options: Iterable[PipelineOption | str] | None = None,
    input_slot: str = "both",
    visibility: str = "visible",
    default_selected: bool = False,
    produces_execution_variants: bool = False,
    auto_run_after: str | None = None,
    run_once: bool = False,
    wait_for_artifacts: bool = False,
    execution_mode: str = "coordinator",
    native_parallelism: bool = False,
    graph_factory: Callable[..., StageGraph] | None = None,
    product_requires: Iterable | None = None,
    process_state_keys: Iterable[str] | None = None,
) -> Callable[[_PipelineFunction], _PipelineFunction]:
    """Register a function pipeline.

    The decorated function receives a PipelineContext. It can write outputs via
    ctx.output.h5.write()/ctx.output.h5.write_many(), return a StageGraph,
    return a ProcessResult or metrics dict, or return None.

    auto_run_after schedules this companion whenever the named pipeline enters
    the plan. run_once keeps its execution shared even after a variant producer.
    wait_for_artifacts joins background exports before an artifact consumer runs.
    """

    def decorator(func: _PipelineFunction) -> _PipelineFunction:
        required = list(requires or [])
        missing = find_missing_dependencies(required)
        available = len(missing) == 0
        declared_options = _pipeline_options(options or ())
        descriptor = PipelineDescriptor(
            name=name,
            description=description or (inspect.getdoc(func) or ""),
            available=available,
            input_slot=input_slot,
            requires=required,
            missing_deps=missing,
            dag_requires=_pipeline_keys(dag_requires or ()),
            dag_produces=_pipeline_keys(dag_produces or ()),
            options=declared_options,
            visibility=visibility,
            default_selected=bool(default_selected),
            produces_execution_variants=bool(produces_execution_variants),
            auto_run_after=auto_run_after,
            run_once=bool(run_once),
            wait_for_artifacts=bool(wait_for_artifacts),
            execution_mode=execution_mode,
            native_parallelism=bool(native_parallelism),
            graph_factory=graph_factory,
            product_requires=tuple(product_requires or ()),
            process_state_keys=_pipeline_keys(process_state_keys) if process_state_keys is not None else None,
            pipeline_factory=lambda: FunctionPipeline(
                name=name,
                description=description or (inspect.getdoc(func) or ""),
                func=func,
                input_slot=input_slot,
                requires=required,
                missing_deps=missing,
                available=available,
                dag_requires=_pipeline_keys(dag_requires or ()),
                dag_produces=_pipeline_keys(dag_produces or ()),
                options=declared_options,
                visibility=visibility,
                default_selected=bool(default_selected),
                produces_execution_variants=bool(produces_execution_variants),
                auto_run_after=auto_run_after,
                run_once=bool(run_once),
                wait_for_artifacts=bool(wait_for_artifacts),
            ),
            source_path=_source_path(func),
        )
        PIPELINE_REGISTRY[name] = descriptor
        return func

    return decorator


def _pipeline_keys(keys: Iterable[str]) -> tuple[str, ...]:
    return tuple(str(key).strip() for key in keys if str(key).strip())


def _pipeline_options(
    options: Iterable[PipelineOption | str],
) -> tuple[PipelineOption, ...]:
    normalized: list[PipelineOption] = []
    names: set[str] = set()
    for option in options:
        item = (
            option
            if isinstance(option, PipelineOption)
            else PipelineOption(name=str(option), label=str(option))
        )
        name = item.name.strip()
        if not name:
            raise ValueError("Pipeline option names cannot be empty.")
        if name in names:
            raise ValueError(f"Duplicate pipeline option name: '{name}'")
        names.add(name)
        normalized.append(
            PipelineOption(
                name=name,
                label=item.label.strip() or name,
                description=item.description.strip(),
                default_enabled=bool(item.default_enabled),
                requires=_pipeline_keys(item.requires),
                dag_requires=_pipeline_keys(item.dag_requires),
            )
        )
    known_names = {option.name for option in normalized}
    for option in normalized:
        unknown = set(option.requires) - known_names
        if unknown:
            raise ValueError(
                f"Pipeline option '{option.name}' requires unknown option(s): "
                + ", ".join(sorted(unknown))
            )
        if option.name in option.requires:
            raise ValueError(
                f"Pipeline option '{option.name}' cannot require itself."
            )
    return tuple(normalized)


@dataclass
class ProcessResult:
    metrics: dict[str, Any]
    attrs: dict[str, Any] | None = None  # attributes stored on the pipeline group
    output_h5_path: str | None = None


@dataclass
class ExecutionVariant:
    """One isolated downstream execution emitted by a pipeline."""

    name: str
    state: dict[str, object]
    output_namespace: str
    artifact_namespace: str
    provenance: Mapping[str, object]
    artifact_suffix: str | None = None


def with_attrs(data: Any, attrs: dict[str, Any]) -> DatasetValue:
    """Convenience helper to attach attributes to a dataset value."""
    return DatasetValue(data=data, attrs=attrs)


class ProcessPipeline:
    name: str
    description: str
    available: bool
    missing_deps: list[str]
    requires: list[str]
    dag_requires: tuple[str, ...] = ()
    dag_produces: tuple[str, ...] = ()
    options: tuple[PipelineOption, ...] = ()
    input_slot: str = "both"
    visibility: str = "visible"
    default_selected: bool = False
    produces_execution_variants: bool = False
    auto_run_after: str | None = None
    run_once: bool = False
    wait_for_artifacts: bool = False
    source_path: str | None = None

    def __init__(self) -> None:
        if not getattr(self, "name", None):
            module_name = (self.__class__.__module__ or "").rsplit(".", 1)[-1]
            self.name: str = module_name or self.__class__.__name__
        self.source_path = _source_path(self.__class__)

    def run(self, ctx: PipelineContext) -> StageGraph | ProcessResult | Mapping[str, Any] | None:
        raise NotImplementedError


class FunctionPipeline(ProcessPipeline):
    def __init__(
        self,
        *,
        name: str,
        description: str,
        func: Callable[[PipelineContext], StageGraph | ProcessResult | Mapping[str, Any] | None],
        input_slot: str,
        requires: list[str],
        missing_deps: list[str],
        available: bool,
        dag_requires: tuple[str, ...],
        dag_produces: tuple[str, ...],
        options: tuple[PipelineOption, ...],
        visibility: str,
        default_selected: bool,
        produces_execution_variants: bool,
        auto_run_after: str | None,
        run_once: bool,
        wait_for_artifacts: bool = False,
    ) -> None:
        self.name = name
        self.description = description
        self.func = func
        self.input_slot = input_slot
        self.requires = requires
        self.missing_deps = missing_deps
        self.available = available
        self.dag_requires = dag_requires
        self.dag_produces = dag_produces
        self.options = options
        self.visibility = visibility
        self.default_selected = default_selected
        self.produces_execution_variants = produces_execution_variants
        self.auto_run_after = auto_run_after
        self.run_once = run_once
        self.wait_for_artifacts = wait_for_artifacts
        self.source_path = _source_path(func)

    def run(self, ctx: PipelineContext) -> StageGraph | ProcessResult | Mapping[str, Any] | None:
        return self.func(ctx)


@dataclass(frozen=True)
class PipelineSelection:
    """Resolved choices needed to build graphs without scientific execution."""

    names: tuple[str, ...]
    targets: tuple[str, ...]
    options: Mapping[str, Iterable[str]]

    def options_for(self, pipeline: str) -> frozenset[str]:
        return frozenset(self.options.get(pipeline, ()))

    def pipeline_scheduled(self, pipeline: str) -> bool:
        return pipeline in self.names

    def pipeline_targeted(self, pipeline: str) -> bool:
        return pipeline in (self.targets or self.names)


@dataclass
class PipelineDescriptor:
    name: str
    description: str
    available: bool
    input_slot: str = "both"
    # To avoid Python Mutable Default Arguments
    requires: list[str] = field(default_factory=list)
    missing_deps: list[str] = field(default_factory=list)
    dag_requires: tuple[str, ...] = ()
    dag_produces: tuple[str, ...] = ()
    options: tuple[PipelineOption, ...] = ()
    visibility: str = "visible"
    default_selected: bool = False
    produces_execution_variants: bool = False
    # Automatically include this pipeline when its predecessor is scheduled.
    auto_run_after: str | None = None
    # Keep shared products outside execution-variant fan-out and namespaces.
    run_once: bool = False
    pipeline_factory: Callable[[], ProcessPipeline] | None = None
    error_msg: str = ""
    source_path: str | None = None
    # Reports and other sidecar consumers need completed background exports.
    wait_for_artifacts: bool = False
    execution_mode: str = "coordinator"
    native_parallelism: bool = False

    graph_factory: Callable[..., StageGraph] | None = None
    product_requires: tuple = ()
    # Limit the state copied at worker startup when it only needs named bindings.
    process_state_keys: tuple[str, ...] | None = None

    def build_graph(
        self, options: Iterable[str] = (), *, selection: PipelineSelection | None = None,
    ) -> StageGraph | None:
        if self.graph_factory is None:
            return None
        kwargs: dict[str, tuple[str, ...] | PipelineSelection] = {"options": tuple(options)}
        if selection is not None and "selection" in inspect.signature(self.graph_factory).parameters:
            kwargs["selection"] = selection
        return self.graph_factory(**kwargs)

    def __post_init__(self) -> None:
        if self.execution_mode not in {"coordinator", "process"}:
            raise ValueError(f"Unsupported pipeline execution mode: {self.execution_mode}")

    def instantiate(self) -> ProcessPipeline:
        """Factory method to create the actual pipeline instance."""
        if not self.available or self.pipeline_factory is None:
            return MissingPipeline(
                self.name,
                self.error_msg or self.description,
                self.missing_deps,
                self.requires,
            )
        return self.pipeline_factory()


class MissingPipeline(ProcessPipeline):
    """Placeholder for pipelines whose dependencies are missing."""

    available = False

    def __init__(
        self, name: str, description: str, missing_deps: list[str], requires: list[str]
    ) -> None:
        # super().__init__()
        self.name = name
        self.description = description or "Pipeline unavailable (missing dependencies)."
        self.missing_deps = missing_deps
        self.requires = requires

    def run(self, h5file):
        missing = ", ".join(
            self.missing_deps or self.requires or ["unknown dependency"]
        )
        raise ImportError(
            f"Pipeline '{self.name}' unavailable. Missing dependencies: {missing}"
        )


def _source_path(obj: object) -> str | None:
    try:
        return inspect.getsourcefile(obj)
    except (OSError, TypeError):
        return None
