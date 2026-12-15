"""Execute one descriptor with the same checkpoints in either process mode."""

from __future__ import annotations

from collections.abc import Callable, Generator, Mapping
from concurrent.futures import Future
from contextlib import closing, contextmanager, nullcontext
from dataclasses import dataclass, field, replace
from time import perf_counter
from typing import TYPE_CHECKING

from input_output.artifact_ownership import (
    ArtifactOwnership, ArtifactScope, artifact_transaction, current_artifact_transaction,
)
from input_output.output_manager import OutputManager
from input_output.writers.deferred import capture_artifact_writes
from input_output.writers.h5 import h5_write_checkpoint
from utils.logger import Logger

from pipeline_engine.context import (
    PipelineContext, PipelineInputs, apply_pipeline_result, finish_pipeline, managed_invocation,
)
from pipeline_engine.execution.errors import PipelineSkipped, format_pipeline_exception
from pipeline_engine.execution.protocol import InvocationOutcome, InvocationSettings
from pipeline_engine.execution.suspension import StageWait, run_to_completion
from pipeline_engine.planning.base import ExecutionVariant, PipelineDescriptor, ProcessResult
from pipeline_engine.resources import current_resources

if TYPE_CHECKING:
    from h5py import File

    from data_manager import ProductHandle
    from pipeline_engine.data.scratch import RunArrayStorage
    from pipeline_engine.execution.background_artifacts import BackgroundArtifacts
    from pipeline_engine.output.output_model import OutputModel
    from pipeline_engine.planning.base import ProcessPipeline


@dataclass(frozen=True)
class InvocationEnvironment:
    """Resources and settings shared by invocations in the same process."""

    inputs: PipelineInputs
    settings: InvocationSettings
    work_h5: OutputModel | File
    scratch: RunArrayStorage | None = None
    computation_cache: dict[object, object] | None = None
    background_artifacts: BackgroundArtifacts | None = None


@dataclass(frozen=True)
class PipelineInvocation:
    """State, output scope, and product bindings for one descriptor call."""

    environment: InvocationEnvironment
    output_manager: OutputManager
    variables: dict[str, object]
    execution_variant: ExecutionVariant | None = None
    scope_variant_output: bool = False
    product_inputs: Mapping[str, ProductHandle | Future[ProductHandle | None] | None] = field(default_factory=dict)
    on_product_commit: Callable[[str, str, ProductHandle], None] | None = None
    product_owner_id: str | None = None

    @property
    def output_variant(self) -> ExecutionVariant | None:
        """Only fan-out writes to a variant namespace."""
        return self.execution_variant if self.scope_variant_output else None


def _run_pipeline_descriptor(
    pipeline_desc: PipelineDescriptor,
    invocation: PipelineInvocation,
) -> InvocationOutcome:
    return run_to_completion(_pipeline_steps(pipeline_desc, invocation))


def _pipeline_steps(
    pipeline_desc: PipelineDescriptor,
    invocation: PipelineInvocation,
) -> Generator[StageWait, None, InvocationOutcome]:
    """Build the context, execute under checkpoint, and start accepted exports."""

    pipeline = pipeline_desc.instantiate()
    output_variant = invocation.output_variant
    label = (
        f"{pipeline.name} [{output_variant.name}]"
        if output_variant is not None and output_variant.output_namespace
        else pipeline.name
    )
    variant = invocation.execution_variant
    variant_name = variant.name if variant is not None else "shared"
    started_at = perf_counter()
    Logger.log(f"[START] {label}")
    Logger.log_perf(
        f"START pipeline={pipeline.name} variant={variant_name} "
        f"stage=invocation at={started_at:.6f}"
    )
    ctx = _build_pipeline_context(pipeline_desc, pipeline.name, invocation)
    try:
        # Artifact consumers may write intermediate images they need immediately.
        capture = None if pipeline_desc.wait_for_artifacts else ctx._capture_artifact_write

        def commit_outer(paths=()):
            checkpoint.commit(paths)

        steps = _execute_pipeline(pipeline_desc, pipeline, ctx, commit_outer)
        with managed_invocation(ctx), capture_artifact_writes(capture), closing(steps):
            while True:
                with _pipeline_checkpoint(ctx.runtime.work_h5, ctx.state.raw, ctx.output.manager,
                                          ctx._background_artifacts, owner=label) as checkpoint:
                    try:
                        waiting = next(steps)
                    except StopIteration as finished:
                        outcome = finished.value
                        break
                # The next turn snapshots current state, including work accepted
                # by other invocations while this one was parked.
                yield waiting
    except PipelineSkipped as exc:
        ctx._cancel_artifacts()
        outcome = InvocationOutcome(pipeline.name, status="skipped", reason=str(exc))
    except Exception as exc:
        ctx._cancel_artifacts()
        Logger.log_error(f"{pipeline.name}: {exc}")
        _log_invocation_end(pipeline.name, variant_name, "failed", started_at)
        raise RuntimeError(format_pipeline_exception(exc, pipeline)) from exc
    except BaseException:
        ctx._cancel_artifacts()
        _log_invocation_end(pipeline.name, variant_name, "interrupted", started_at)
        raise
    # Publish the invocation snapshot only after its outer checkpoint accepts
    # every legacy result. Stage graphs publish their earlier handoffs separately.
    ctx._start_artifacts()
    if outcome.status != "succeeded":
        Logger.log(f"[{outcome.status.upper()}] {label}: {outcome.reason}")
    elif ctx.artifacts_pending:
        Logger.log(f"[OK] {label}: calculations complete; artifact exports continue in background.")
    else:
        Logger.log(f"[OK] {label}")
    _log_invocation_end(pipeline.name, variant_name, outcome.status, started_at)
    return outcome


def _build_pipeline_context(
    descriptor: PipelineDescriptor,
    pipeline_name: str,
    invocation: PipelineInvocation,
) -> PipelineContext:
    environment = invocation.environment
    inputs = environment.inputs
    settings = environment.settings
    output_variant = invocation.output_variant
    return PipelineContext(
        work_h5=environment.work_h5,
        holodoppler_h5=inputs.hd.h5.h5file,
        dopplerview_h5=inputs.dv.h5.h5file,
        holodoppler_config=inputs.hd.config,
        dopplerview_config=inputs.dv.config,
        shared_inputs=inputs,
        scratch=environment.scratch,
        computation_cache=environment.computation_cache,
        background_artifacts=environment.background_artifacts,
        preferred_input=descriptor.input_slot,
        pipeline_name=pipeline_name,
        pipeline_options=settings.pipeline_options,
        pipeline_order=settings.pipeline_order,
        pipeline_targets=settings.pipeline_targets,
        settings=settings.run_settings,
        velocity_estimation_method=None,
        execution_variant=invocation.execution_variant,
        output_manager=invocation.output_manager,
        processing_root=output_variant.output_namespace if output_variant is not None else None,
        output_provenance=output_variant.provenance if output_variant is not None else None,
        variables=invocation.variables,
        product_inputs=invocation.product_inputs,
        on_product_commit=invocation.on_product_commit,
        product_owner_id=invocation.product_owner_id,
    )


def _log_invocation_end(pipeline_name: str, variant_name: str, status: str, started_at: float) -> None:
    ended_at = perf_counter()
    Logger.log_perf(
        f"END pipeline={pipeline_name} variant={variant_name} "
        f"stage=invocation status={status} at={ended_at:.6f} wall={ended_at - started_at:.3f}s"
    )


def _execute_pipeline(
    pipeline_desc: PipelineDescriptor,
    pipeline: ProcessPipeline,
    ctx: PipelineContext,
    commit_outer,
) -> Generator[StageWait, None, InvocationOutcome]:
    """Calculate and persist a descriptor within its output checkpoint."""
    pipeline_name = ctx.runtime.pipeline_name
    variant_name = ctx.execution_variant.name if ctx.execution_variant is not None else "shared"
    budget = current_resources()
    admission_started = perf_counter()
    with budget.compute() if budget else nullcontext():
        compute_started = perf_counter()
        result = pipeline.run(ctx)
    Logger.log_perf(
        f"pipeline={pipeline_name} variant={variant_name} "
        f"stage=setup callback={perf_counter() - compute_started:.3f}s "
        f"resource_wait={compute_started - admission_started:.3f}s"
    )
    from pipeline_engine.stage_graph import StageGraph
    from pipeline_engine.stage_graph.executor import StageGraphExecutor

    if isinstance(result, StageGraph):
        outcome = yield from StageGraphExecutor(result, ctx, commit_outer, _pipeline_checkpoint).steps()
        result = None
    else:
        outcome = InvocationOutcome(pipeline_name)

    if ctx.execution_variants and not pipeline_desc.produces_execution_variants:
        raise ValueError(
            f"Pipeline '{pipeline_name}' published execution variants without "
            "declaring produces_execution_variants=True."
        )
    if pipeline_desc.produces_execution_variants and not ctx.execution_variants:
        raise ValueError(
            f"Pipeline '{pipeline_name}' declared execution variants but "
            "published none."
        )
    if result is not None:
        write_started = perf_counter()
        Logger.log_perf(
            f"START pipeline={pipeline_name} variant={variant_name} "
            f"stage=output_serialization at={write_started:.6f}"
        )
        apply_pipeline_result(ctx, result)
        Logger.log_perf(
            f"END pipeline={pipeline_name} variant={variant_name} "
            f"stage=output_serialization at={perf_counter():.6f} "
            f"wall={perf_counter() - write_started:.3f}s"
        )
    if isinstance(result, ProcessResult):
        result.output_h5_path = str(ctx.runtime.work_h5.filename)
    finish_pipeline(ctx, pipeline_name)
    return replace(
        outcome, variants=ctx.execution_variants, variant_failures=ctx.execution_variant_failures,
    )


@contextmanager
def _pipeline_checkpoint(work_h5, variables, output_manager, background_artifacts=None, *, owner=None):
    """Restore one invocation and remove only artifacts explicitly owned by it."""
    state = dict(variables)
    parent_owner = current_artifact_transaction()
    registry = (background_artifacts.ownership if background_artifacts else
                parent_owner._registry if parent_owner is not None else ArtifactOwnership())
    transaction = ArtifactScope(registry, output_manager.layout.ef_dir)
    try:
        with (work_h5.writing_as(owner) if owner is not None and hasattr(work_h5, "writing_as") else nullcontext(),
              artifact_transaction(transaction), h5_write_checkpoint(work_h5) as h5_checkpoint):
            class Checkpoint:
                def commit(self, paths=()):
                    h5_checkpoint.commit(paths)
                    state.clear()
                    state.update(variables)
                    transaction.commit()

            yield Checkpoint()
    except BaseException:
        variables.clear()
        variables.update(state)
        transaction.rollback()
        raise
