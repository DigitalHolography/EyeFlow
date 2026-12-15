"""Runtime execution helpers for resolved EyeFlow pipelines."""

import json
import multiprocessing
from collections.abc import Callable, Generator, Mapping, Sequence
from contextlib import ExitStack
from dataclasses import dataclass, field, replace
from functools import partial
from pathlib import Path
from time import perf_counter
from uuid import uuid4

from app_settings import UserSettings, selected_velocity_methods

from input_output.readers.h5 import PipelineInputSource, RawH5SourceReader
from input_output.readers.h5 import load_h5_sidecar_config
from input_output.output_manager import OutputManager, OutputType
from pipeline_engine.data.scratch import RunArrayStorage
from input_output.writers.h5 import write_root_attributes
from input_output.writers.h5_initialization import initialize_output_h5, initialize_acquisition_metadata
from input_output.writers.h5_output import PipelineH5Output
from utils.logger import Logger


from pipeline_engine.planning.base import ExecutionVariant, PipelineDescriptor, PipelineSelection
from pipeline_engine.execution.background_artifacts import BackgroundArtifacts
from pipeline_engine.context import PipelineInputs
from pipeline_engine.planning.dag import PipelineDAG
from pipeline_engine.execution.invocation import (
    InvocationEnvironment, PipelineInvocation, _pipeline_steps,
)
from pipeline_engine.data.storage import ProductStorage
from pipeline_engine.output.output_model import OutputModel
from pipeline_engine.resources import ResourceBudget, current_resources
from pipeline_engine.io.input.service import InputService, InputPolicy
from pipeline_engine.execution.scheduler import CoordinatorScheduler
from pipeline_engine.execution.dependencies import DependencyAvailability, dependency_availability
from pipeline_engine.execution.process_executor import ProcessExecutor
from pipeline_engine.execution.protocol import InvocationSettings
from pipeline_engine.execution.suspension import StageWait
from pipeline_engine.stage_graph.model import StageGraph
from pipeline_engine.output.completion import AcquisitionCompletion
from pipeline_engine.product_exchange import PipelineInvocationId, ProductId, ProductExchangeRegistry
from pipeline_engine.product_exchange.acceptance import ProductAcceptance


def _bind_product_requirements(registry, descriptors, identity, seen):
    """Declare qualified demands, including named variants not yet produced."""
    if identity in seen:
        return
    seen.add(identity)
    descriptor = descriptors[identity.pipeline]
    for requirement in descriptor.product_requires:
        product_id = requirement.resolve(identity)
        registry.declare(product_id)
        registry.add_dependent(product_id, identity)
        _bind_product_requirements(registry, descriptors, product_id.producer, seen)


class PipelineRunError(RuntimeError):
    """An incomplete run whose successful products remain available."""

    def __init__(self, message: str, output_h5_path: Path):
        super().__init__(message)
        self.output_h5_path = output_h5_path


def run_pipelines_to_output(
    *,
    output_manager: OutputManager,
    pipelines: Sequence[PipelineDescriptor],
    target_names: Sequence[str] = (),
    pipeline_options: Mapping[str, Sequence[str]] | None = None,
    settings: UserSettings | None = None,
    holodoppler_h5: Path | None,
    dopplerview_h5: Path | None,
    on_pipeline_start: Callable[[str, int, int], None] | None = None,
    on_pipeline_success: Callable[[str], None] | None = None,
    on_progress: Callable[[], None] | None = None,
    background_artifacts: BackgroundArtifacts | None = None,
    on_finalization_ready: Callable[[AcquisitionCompletion], None] | None = None,
) -> Path:
    """Run resolved pipelines and write outputs through an OutputManager."""
    setup_started = perf_counter()
    Logger.log_perf(f"START stage=run/runtime_setup at={setup_started:.6f}")
    settings = (settings if settings is not None else UserSettings.current()).for_run()
    with Logger.perf_stage("run/runtime_output_prepare"):
        output_manager.prepare()
    output_h5_path = output_manager.path_for(OutputType.H5)
    budget = current_resources() or ResourceBudget()
    with budget.activate(), settings.activate():
        with Logger.perf_stage("run/product_storage"):
            storage = ProductStorage(budget=budget)
        try:
            work_h5 = OutputModel(storage, output_h5_path)
            wait_for_exports = background_artifacts is None
            background_artifacts = background_artifacts or BackgroundArtifacts()
            completion = AcquisitionCompletion(work_h5, artifacts=background_artifacts, budget=budget)
            io = completion.io
        except BaseException:
            # Until completion successfully accepts ownership, this caller owns
            # the freshly allocated store and must clean up failed setup.
            storage.close()
            raise
        def progress():
            io.check_health()
            if on_progress is not None:
                on_progress()
        try:
            with ExitStack() as stack:
                with Logger.perf_stage("run/run_array_storage"):
                    scratch = stack.enter_context(
                        RunArrayStorage(output_manager.layout.ef_dir, metrics=storage.metrics)
                    )
                stack.callback(io.close_input)
                Logger.log_perf(f"END stage=run/runtime_setup at={perf_counter():.6f} wall={perf_counter() - setup_started:.6f}s")
                return _execute_input(
                    completion=completion,
                    work_h5=work_h5,
                    output_h5_path=output_h5_path,
                    output_manager=output_manager,
                    stack=stack,
                    scratch=scratch,
                    pipelines=pipelines,
                    target_names=target_names,
                    pipeline_options=pipeline_options or {},
                    holodoppler_h5=holodoppler_h5,
                    dopplerview_h5=dopplerview_h5,
                    on_pipeline_start=on_pipeline_start,
                    on_pipeline_success=on_pipeline_success,
                    on_progress=progress,
                    wait_for_exports=wait_for_exports,
                )
        except BaseException as exc:
            if not isinstance(exc, Exception):
                completion.close()
                raise
            raise
        finally:
            # Workers and input mappings have closed before payload ownership
            # is either transferred to the batch or completed here.
            if completion.closed:
                pass
            elif on_finalization_ready is None:
                completion.finish()
            else:
                try:
                    on_finalization_ready(completion)
                except BaseException:
                    completion.close()
                    raise



@dataclass(frozen=True)
class _InputSources:
    """Run-owned replay service and the shared source views it supplies."""

    service: InputService
    files: dict
    configs: dict
    shared: PipelineInputs


@dataclass(frozen=True)
class _ExecutionPlan:
    """Preflight declarations reused by input planning and variant registration."""

    dag: PipelineDAG
    descriptors: dict[str, PipelineDescriptor]
    graphs: dict[str, StageGraph | None]
    variant_dependents: set[str]
    registry: ProductExchangeRegistry
    run_id: str


@dataclass
class _ExecutionStatus:
    """One input's outcomes; the scheduler shares these dictionaries by reference."""

    execution_variants: list[ExecutionVariant] = field(default_factory=list)
    variant_failures: dict[str, str] = field(default_factory=dict)
    shared_status: dict[str, str] = field(default_factory=dict)
    branch_status: dict[str, dict[str, str]] = field(default_factory=dict)
    pipeline_failures: dict[str, str] = field(default_factory=dict)
    pipeline_skips: dict[str, str] = field(default_factory=dict)


def _execute_input(
    *,
    completion,
    work_h5,
    output_h5_path,
    output_manager: OutputManager,
    stack: ExitStack,
    scratch: RunArrayStorage,
    pipelines: Sequence[PipelineDescriptor],
    target_names: Sequence[str],
    pipeline_options: Mapping[str, Sequence[str]],
    holodoppler_h5: Path | None,
    dopplerview_h5: Path | None,
    on_pipeline_start: Callable[[str, int, int], None] | None,
    on_pipeline_success: Callable[[str], None] | None,
    on_progress: Callable[[], None] | None,
    wait_for_exports: bool,
) -> Path:
    """Prepare sources and execution, run the plan, then finalize input status.

    The caller's ExitStack remains responsible for worker, client and source
    cleanup. Final output ownership remains with AcquisitionCompletion.
    """
    io = completion.io
    settings = UserSettings.current()
    hd_h5, dv_h5 = io.open_sources(holodoppler_h5, dopplerview_h5)
    _initialize_work_h5(
        work_h5=work_h5, pipelines=pipelines, target_names=target_names,
        pipeline_options=pipeline_options,
        holodoppler_h5=holodoppler_h5, dopplerview_h5=dopplerview_h5,
        hd_source_h5=hd_h5, dv_source_h5=dv_h5,
    )
    sources = _prepare_input_replay(io, work_h5, hd_h5, dv_h5)
    with Logger.perf_stage("run/plan_graph_construction"):
        plan = _build_execution_plan(pipelines, target_names, pipeline_options)
    sources.service.configure(
        plan.graphs,
        execution_order=tuple(p.name for p in pipelines),
        expected_invocations={name: selected_velocity_methods(settings.velocity_estimation_method)
                              for name in plan.variant_dependents},
    )
    status = _ExecutionStatus()
    variables: dict[str, object] = {}
    invocation_settings = InvocationSettings(
        configs=sources.configs, pipeline_options=dict(pipeline_options),
        pipeline_order=tuple(pipeline.name for pipeline in pipelines),
        pipeline_targets=tuple(target_names),
        run_settings=settings,
    )
    with Logger.perf_stage("run/scheduler_setup"):
        scheduler = _create_scheduler(
            stack=stack, work_h5=work_h5, output_manager=output_manager,
            pipelines=pipelines, pipeline_options=pipeline_options,
            sources=sources, plan=plan, status=status, variables=variables,
            settings=invocation_settings, on_pipeline_start=on_pipeline_start,
            on_pipeline_success=on_pipeline_success, on_progress=on_progress,
        )
    shared_invocation = PipelineInvocation(
        environment=InvocationEnvironment(
            inputs=sources.shared,
            settings=invocation_settings,
            work_h5=work_h5,
            scratch=scratch,
            computation_cache={},
            background_artifacts=completion.artifacts,
        ),
        output_manager=output_manager,
        variables=variables,
    )
    _execute_coordinator_pipelines(
        scheduler, plan, status, sources, shared_invocation, completion,
        on_pipeline_start=on_pipeline_start, on_pipeline_success=on_pipeline_success,
        on_progress=on_progress,
    )
    _finish_input_execution(
        work_h5, output_h5_path, status, completion,
        wait_for_exports=wait_for_exports,
    )
    return output_h5_path


def _prepare_input_replay(io, work_h5, hd_h5, dv_h5) -> _InputSources:
    """Register replay cleanup and build the shared typed HD/DV source views."""
    started = perf_counter()
    Logger.log_perf(
        f"START pipeline=run variant=shared stage=input_replay_setup at={started:.6f}"
    )
    settings = UserSettings.current()
    service = io.start_input(InputPolicy(
        input_backend=settings.input_backend,
        unknown_transport=settings.input_unknown_transport,
    ))
    hd_config = load_h5_sidecar_config(hd_h5, source="hd")
    write_root_attributes(work_h5, {"band_limited_harmonics": settings.band_limited_harmonics})
    dv_config = load_h5_sidecar_config(dv_h5, source="dv")
    files = io.files
    shared = PipelineInputs(
        hd=PipelineInputSource(RawH5SourceReader(h5file=files["hd"], label="HD"), hd_config),
        dv=PipelineInputSource(RawH5SourceReader(h5file=files["dv"], label="DV"), dv_config),
    )
    with work_h5.checkpoint():
        initialize_acquisition_metadata(work_h5, shared.hd)
    Logger.log_perf(
        f"END pipeline=run variant=shared stage=input_replay_setup "
        f"at={perf_counter():.6f} wall={perf_counter() - started:.3f}s"
    )
    return _InputSources(service, files, {"hd": hd_config, "dv": dv_config}, shared)


def _build_execution_plan(pipelines, target_names, pipeline_options) -> _ExecutionPlan:
    """Build each stage graph once and identify variant-scoped consumers."""
    dag = PipelineDAG(pipelines)
    selection = PipelineSelection(
        tuple(item.name for item in pipelines), tuple(target_names), pipeline_options,
    )
    variant_dependents = {
        name
        for producer in pipelines if producer.produces_execution_variants
        for name in dag.dependents_of(
            producer.name, transitive=True, pipeline_options=pipeline_options,
        )
    }
    variant_dependents.difference_update(p.name for p in pipelines if p.run_once)
    run_id = uuid4().hex
    registry = ProductExchangeRegistry()
    graphs = {}
    for descriptor in pipelines:
        identity = PipelineInvocationId(run_id, descriptor.name)
        registry.register_invocation(identity)
        graph = descriptor.build_graph(
            pipeline_options.get(descriptor.name, ()), selection=selection,
        )
        graphs[descriptor.name] = graph
        _declare_invocation_products(registry, identity, graph)
    return _ExecutionPlan(
        dag, {p.name: p for p in pipelines}, graphs, variant_dependents, registry, run_id,
    )


def _declare_invocation_products(registry, identity, graph) -> None:
    """Declare exposed graph products for an already registered invocation."""
    if graph is not None:
        for stage in graph.stages:
            for product in stage.products:
                if product.exposed:
                    registry.declare(ProductId(identity, product.id))


def _create_scheduler(
    *, stack, work_h5, output_manager, pipelines, pipeline_options,
    sources, plan, status, variables, settings,
    on_pipeline_start, on_pipeline_success, on_progress,
) -> CoordinatorScheduler:
    """Wire coordinator acceptance and worker transport to the existing scheduler."""
    bound = set()
    for descriptor in pipelines:
        _bind_product_requirements(
            plan.registry, plan.descriptors, PipelineInvocationId(plan.run_id, descriptor.name), bound,
        )
    acceptance = ProductAcceptance(
        model=work_h5, state=variables, destination=output_manager.layout.ef_dir,
        inputs=sources.files, registry=plan.registry,
    )
    executor = ProcessExecutor(
        context=multiprocessing.get_context("spawn"), input_service=sources.service,
        inputs=sources.files, model=work_h5, manager=output_manager, budget=current_resources(),
        state=variables, acceptance=acceptance, registry=plan.registry,
        run_id=plan.run_id, settings=settings,
    )
    stack.callback(executor.close)
    return CoordinatorScheduler(
        pipelines=[replace(p, execution_mode="coordinator")
                   if p.name in plan.variant_dependents or p.produces_execution_variants
                   or p.wait_for_artifacts else p for p in pipelines],
        dag=plan.dag, options=pipeline_options, executor=executor,
        statuses=status.shared_status, failures=status.pipeline_failures, skips=status.pipeline_skips,
        on_start=on_pipeline_start, on_success=on_pipeline_success, on_progress=on_progress,
        registry=plan.registry, on_input_eligibility=sources.service.update_prefetch,
        on_resume=sources.service.activate, variant_dependents=plan.variant_dependents,
    )


def _execute_coordinator_pipelines(
    scheduler, plan, status, sources, shared_invocation: PipelineInvocation, completion,
    *, on_pipeline_start, on_pipeline_success, on_progress,
) -> None:
    """Dispatch ready coordinator jobs, checkpoint outcomes, and notify progress."""
    work_h5 = shared_invocation.environment.work_h5
    executor = scheduler.executor

    def invoke(pipeline_index: int, descriptor: PipelineDescriptor) -> Generator[StageWait, None, None]:
        # Only consumers of artifacts wait; ordinary calculations keep running.
        completion.collect_artifacts(wait=descriptor.wait_for_artifacts)
        if descriptor.wait_for_artifacts:
            work_h5.flush()
        if on_pipeline_start is not None:
            on_pipeline_start(descriptor.name, pipeline_index, scheduler.total)
        sources.service.activate(descriptor.name)
        is_variant_dependent = descriptor.name in plan.variant_dependents
        invocation = replace(
            shared_invocation,
            product_inputs={} if is_variant_dependent else executor.product_inputs(
                descriptor, deferred=descriptor.graph_factory is not None,
            ),
            on_product_commit=partial(
                executor.acceptance.accept_local, executor.invocation_id(descriptor),
            ),
        )
        dependencies = plan.dag.dependencies_of(
            descriptor.name, pipeline_options=scheduler.options, include_products=False,
        )
        if is_variant_dependent and status.execution_variants:
            succeeded = yield from _run_variant_pipeline(
                descriptor, dependencies, invocation, status, executor,
            )
        else:
            succeeded = yield from _run_shared_pipeline(
                descriptor, dependencies, invocation, plan, status, executor,
            )
        completion.collect_artifacts()
        _write_execution_variant_status(
            work_h5,
            [v for v in status.execution_variants if v.name not in status.variant_failures],
            status.variant_failures,
        )
        _write_pipeline_status(work_h5, status)
        work_h5.flush()
        if succeeded and on_pipeline_success is not None:
            on_pipeline_success(descriptor.name)
        if on_progress is not None:
            on_progress()

    scheduler.run_coordinator(invoke)


def _run_variant_pipeline(
    descriptor, dependencies, invocation: PipelineInvocation, status, executor,
) -> Generator[StageWait, None, bool]:
    """Run a consumer independently in each published execution variant."""
    if descriptor.produces_execution_variants:
        raise RuntimeError("Nested execution-variant producers are not supported.")
    artifacts = invocation.environment.background_artifacts
    variant_state_keys = {key for v in status.execution_variants for key in v.state}
    succeeded = False
    for variant in tuple(status.execution_variants):
        statuses = status.branch_status.setdefault(variant.name, {})
        label = f"{descriptor.name} [{variant.name}]"
        blocked = [dependency for dependency in dependencies
                   if dependency_availability(statuses.get(dependency, status.shared_status.get(dependency)))
                   is not DependencyAvailability.SATISFIED]
        if descriptor.wait_for_artifacts and artifacts is not None:
            blocked.extend(artifacts.failures)
        if blocked:
            statuses[descriptor.name] = "skipped"
            status.pipeline_skips[label] = "Unavailable dependencies: " + ", ".join(blocked)
            status.variant_failures.setdefault(variant.name, status.pipeline_skips[label])
            Logger.log_warning(f"Skipping {label}: {status.pipeline_skips[label]}")
            continue
        # Keep branch bindings isolated while adding newly available shared data.
        for key, value in invocation.variables.items():
            if key not in variant_state_keys:
                variant.state.setdefault(key, value)
        branch_invocation = replace(
            invocation,
            variables=variant.state,
            execution_variant=variant,
            scope_variant_output=True,
            output_manager=invocation.output_manager.for_artifact_namespace(
                variant.artifact_namespace, suffix=variant.artifact_suffix,
            ),
            product_inputs=executor.product_inputs(descriptor, variant.name, deferred=descriptor.graph_factory is not None),
            on_product_commit=partial(
                executor.acceptance.accept_local, executor.invocation_id(descriptor, variant.name),
            ),
        )
        try:
            outcome = yield from _pipeline_steps(descriptor, branch_invocation)
        except Exception as exc:
            Logger.log_warning(f"Failed {label}; continuing safe pipelines: {exc}")
            statuses[descriptor.name] = "failed"
            status.pipeline_failures[label] = str(exc)
            status.variant_failures.setdefault(variant.name, str(exc))
        else:
            statuses[descriptor.name] = outcome.status
            succeeded = outcome.status == "succeeded"
            if outcome.reason:
                status.pipeline_skips[label] = outcome.reason
        executor.acceptance.finalize(
            executor.invocation_id(descriptor, variant.name), status.pipeline_failures.get(label),
        )
    return succeeded


def _run_shared_pipeline(
    descriptor, dependencies, invocation: PipelineInvocation, plan, status, executor,
) -> Generator[StageWait, None, bool]:
    """Run one shared invocation and register any newly published variants."""
    name = descriptor.name
    if status.execution_variants and not descriptor.run_once:
        # Prefer a complete workflow for unrelated shared pipelines.
        canonical = next(
            (v for v in status.execution_variants if v.name not in status.variant_failures),
            status.execution_variants[0],
        )
        invocation.variables.update(canonical.state)
        invocation = replace(invocation, execution_variant=canonical)
    blocked = [dependency for dependency in dependencies
               if dependency_availability(status.shared_status.get(dependency))
               is not DependencyAvailability.SATISFIED]
    artifacts = invocation.environment.background_artifacts
    if descriptor.wait_for_artifacts and artifacts is not None:
        blocked.extend(artifacts.failures)
    succeeded = False
    if blocked:
        status.shared_status[name] = "skipped"
        status.pipeline_skips[name] = "Unavailable dependencies: " + ", ".join(blocked)
        Logger.log_warning(f"Skipping {name}: {status.pipeline_skips[name]}")
    else:
        try:
            outcome = yield from _pipeline_steps(descriptor, invocation)
        except Exception as exc:
            status.shared_status[name] = "failed"
            status.pipeline_failures[name] = str(exc)
            Logger.log_warning(f"Failed {name}; continuing safe pipelines: {exc}")
        else:
            status.shared_status[name] = outcome.status
            succeeded = outcome.status == "succeeded"
            if outcome.reason:
                status.pipeline_skips[name] = outcome.reason
            if outcome.variants:
                _register_execution_variants(
                    outcome.variants, outcome.variant_failures, invocation.environment.work_h5,
                    plan, status, executor,
                )
    executor.acceptance.finalize(
        executor.invocation_id(descriptor),
        status.pipeline_failures.get(name) or status.pipeline_skips.get(name),
    )
    return succeeded


def _register_execution_variants(variants, failures, work_h5, plan, status, executor) -> None:
    """Bind variant provenance and qualify downstream product identities."""
    if status.execution_variants:
        raise RuntimeError("Multiple active execution-variant producers are not supported.")
    status.execution_variants = list(variants)
    status.variant_failures.update(failures)
    for variant in status.execution_variants:
        work_h5.designate_metadata(variant.output_namespace, "runtime")
        PipelineH5Output(work_h5, processing_root=variant.output_namespace).set_attrs(variant.provenance)
    # Graph declarations are reused; only invocation qualification changes.
    for name in plan.descriptors:
        if name not in plan.variant_dependents:
            continue
        descriptor = plan.descriptors[name]
        plan.registry.remove_placeholder(executor.invocation_id(descriptor))
        for variant in status.execution_variants:
            identity = executor.invocation_id(descriptor, variant.name)
            plan.registry.register_invocation(identity)
            _declare_invocation_products(plan.registry, identity, plan.graphs[name])
    for name in plan.descriptors:
        if name in plan.variant_dependents:
            for identity in plan.registry.invocations_for(name):
                _bind_product_requirements(plan.registry, plan.descriptors, identity, set())


def _write_pipeline_status(work_h5, status) -> None:
    """Persist shared and branch outcomes without changing their ownership."""
    write_root_attributes(work_h5, {
        "pipeline_status": json.dumps(
            {"shared": status.shared_status, "variants": status.branch_status}, sort_keys=True,
        ),
        "pipeline_failures": json.dumps(status.pipeline_failures, sort_keys=True),
        "pipeline_skips": json.dumps(status.pipeline_skips, sort_keys=True),
    })


def _finish_input_execution(
    work_h5, output_h5_path, status, completion, *, wait_for_exports,
) -> None:
    """Join required exports and report failure only after safe work completes."""
    background_artifacts = completion.artifacts
    _write_pipeline_status(work_h5, status)
    _write_execution_variant_status(
        work_h5, [v for v in status.execution_variants if v.name not in status.variant_failures],
        status.variant_failures,
    )
    if wait_for_exports and background_artifacts.pending:
        Logger.log("Waiting for background figure exports before completing this run...")
    completion.collect_artifacts(wait=wait_for_exports)
    work_h5.flush()
    artifacts_failed = wait_for_exports and bool(background_artifacts.failures)
    shared_failed = "failed" in status.shared_status.values()
    all_variants_failed = bool(status.execution_variants) and all(
        v.name in status.variant_failures for v in status.execution_variants
    )
    if artifacts_failed or shared_failed or all_variants_failed:
        errors = list(status.pipeline_failures.values()) + [
            f"{name}: {error}" for name, error in background_artifacts.failures.items()
        ]
        raise PipelineRunError("; ".join(errors), output_h5_path)


def _initialize_work_h5(
    *,
    work_h5,
    pipelines: Sequence[PipelineDescriptor],
    target_names: Sequence[str],
    pipeline_options: Mapping[str, Sequence[str]],
    holodoppler_h5: Path | None,
    dopplerview_h5: Path | None,
    hd_source_h5=None,
    dv_source_h5=None,
) -> None:
    started = perf_counter()
    Logger.log_perf(
        f"START pipeline=run variant=shared stage=output_initialization at={started:.6f}"
    )
    with work_h5.checkpoint():
        settings = UserSettings.current()
        initialize_output_h5(
            work_h5,
            holodoppler_source_file=(str(holodoppler_h5) if holodoppler_h5 is not None else None),
            dopplerview_source_file=(
                str(dopplerview_h5) if dopplerview_h5 is not None else None
            ),
            holodoppler_source_h5=hd_source_h5,
            dopplerview_source_h5=dv_source_h5,
        )
        write_root_attributes(work_h5, {
            "pipeline_targets": list(target_names),
            "pipeline_order": [pipeline.name for pipeline in pipelines],
            "velocity_estimation_methods": list(selected_velocity_methods(settings.velocity_estimation_method)),
            "velocity_quantity": "physical_velocity",
            "velocity_unit": "mm/s",
            "band_ratio_frequency_scale_hz": settings.band_ratio_frequency_scale_hz,
            "copy_hd_passthrough": settings.copy_hd_passthrough,
            "pipeline_options": json.dumps(
                {name: list(options) for name, options in pipeline_options.items()},
                sort_keys=True,
            ),
        })
    Logger.log_perf(
        f"END pipeline=run variant=shared stage=output_initialization "
        f"at={perf_counter():.6f} wall={perf_counter() - started:.3f}s"
    )


def _write_execution_variant_status(
    work_h5,
    variants: Sequence[ExecutionVariant],
    failures: Mapping[str, str],
) -> None:
    """Persist generic execution-variant status."""

    write_root_attributes(work_h5, {
        "execution_variant_failures": json.dumps(dict(failures), sort_keys=True),
        "execution_variants_completed": [variant.name for variant in variants],
    })
