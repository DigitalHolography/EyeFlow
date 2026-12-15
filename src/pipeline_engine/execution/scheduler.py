"""Choose dependency-ready work; process transport belongs to ProcessExecutor."""

from collections.abc import Callable, Generator
from concurrent.futures import FIRST_COMPLETED, wait
from contextlib import ExitStack
from contextvars import Context, copy_context
from dataclasses import dataclass

from pipeline_engine.execution.suspension import StageWait
from pipeline_engine.planning.base import PipelineDescriptor
from utils.logger import Logger
from pipeline_engine.product_exchange import ProductStatus
from pipeline_engine.execution.dependencies import DependencyAvailability, dependency_availability


@dataclass
class _CoordinatorJob:
    pipeline: PipelineDescriptor
    steps: Generator[StageWait, None, None]
    context: Context
    waiting: StageWait = StageWait()


class CoordinatorScheduler:
    def __init__(
        self, *, pipelines, dag, options, executor, statuses, failures, skips,
        on_start=None, on_success=None, on_progress=None, registry=None, on_input_eligibility=None,
        on_resume=None, variant_dependents=(),
    ):
        self.pending = list(pipelines)
        self.dag, self.options, self.executor = dag, options, executor
        self.statuses, self.failures, self.skips = statuses, failures, skips
        self.on_start, self.on_success, self.on_progress = on_start, on_success, on_progress
        self.completed = set()
        self.total = len(pipelines)
        self.started = 0
        self.registry = registry
        self.on_input_eligibility = on_input_eligibility
        self.on_resume = on_resume
        self.variant_dependents = frozenset(variant_dependents)
        self.variant_producers = {pipeline.name for pipeline in pipelines if pipeline.produces_execution_variants}
        self.pipelines = tuple(pipelines)
        self._last_input_eligibility = None

    def _refresh_input_eligibility(self):
        if self.on_input_eligibility is None:
            return
        impossible = {name for name, state in self.statuses.items()
                      if dependency_availability(state) is DependencyAvailability.UNAVAILABLE}
        # Propagate before dispatch, regardless of descriptor order. Product
        # requirements deliberately do not enter this whole-invocation closure.
        while True:
            blocked = {pipeline.name for pipeline in self.pipelines
                       if set(self._dependencies(pipeline)) & impossible}
            if blocked <= impossible:
                break
            impossible.update(blocked)
        viable = tuple(p.name for p in self.pipelines
                       if p.name not in impossible and p.name not in self.completed)
        if viable != self._last_input_eligibility:
            self.on_input_eligibility(viable)
            self._last_input_eligibility = viable

    def _dependencies(self, pipeline):
        return self.dag.dependencies_of(pipeline.name, pipeline_options=self.options, include_products=False)

    def _products_ready(self, pipeline):
        if not pipeline.product_requires:
            return True
        identities = self.registry.invocations_for(pipeline.name)
        return bool(identities) and all(
            self.registry.status(requirement.resolve(identity)) != ProductStatus.PENDING
            for identity in identities for requirement in pipeline.product_requires)

    def _finalize(self, pipeline, error=None):
        for identity in self.registry.invocations_for(pipeline.name):
            self.registry.finalize_producer(identity, error or "Producer did not supply product.")

    def _notify_start(self, pipeline):
        self.started += 1
        if self.on_start:
            self.on_start(pipeline.name, self.started, self.total)

    def _notify_completion(self):
        if self.on_progress:
            self.on_progress()

    def _collect(self, *, wait=False):
        for outcome in self.executor.collect(wait=wait):
            self.completed.add(outcome.name)
            self.statuses[outcome.name] = outcome.status
            if outcome.error:
                self.failures[outcome.name] = outcome.error
                Logger.log_warning(f"Failed {outcome.name}; keeping completed products: {outcome.error}")
            elif outcome.reason:
                self.skips[outcome.name] = outcome.reason
            elif outcome.status == "succeeded" and self.on_success:
                self.on_success(outcome.name)
            self._notify_completion()
        self._refresh_input_eligibility()

    def _start_processes(self):
        for pipeline in tuple(self.pending):
            if pipeline.execution_mode != "process":
                continue
            dependencies = self._dependencies(pipeline)
            if not set(dependencies) <= self.completed:
                continue
            if not self._products_ready(pipeline):
                continue
            blocked = [name for name in dependencies
                       if dependency_availability(self.statuses.get(name))
                       is not DependencyAvailability.SATISFIED]
            if blocked:
                self.pending.remove(pipeline)
                self.statuses[pipeline.name] = "skipped"
                self.skips[pipeline.name] = "Unavailable dependencies: " + ", ".join(blocked)
                self.completed.add(pipeline.name)
                self._finalize(pipeline, self.skips[pipeline.name])
                self._notify_start(pipeline)
                self._notify_completion()
                continue
            try:
                admitted = self.executor.start(pipeline)
            except Exception as exc:
                self.statuses[pipeline.name] = "failed"
                self.failures[pipeline.name] = str(exc)
                self.completed.add(pipeline.name)
                self._finalize(pipeline, str(exc))
                self.pending.remove(pipeline)
                self._notify_start(pipeline)
                self._notify_completion()
                continue
            if admitted:
                self.pending.remove(pipeline)
                self.statuses[pipeline.name] = "running"
                self._notify_start(pipeline)

    def _next_coordinator(self, has_parked_jobs: bool) -> PipelineDescriptor | None:
        if not self.executor.coordinator_ready:
            return None
        numerical_pending = has_parked_jobs or self.executor.running or any(
            not pipeline.wait_for_artifacts for pipeline in self.pending
        )
        for pipeline in self.pending:
            if pipeline.execution_mode != "coordinator":
                continue
            if pipeline.wait_for_artifacts and numerical_pending:
                continue
            if pipeline.name in self.variant_dependents and not self.variant_producers <= self.completed:
                continue
            if set(self._dependencies(pipeline)) <= self.completed and (
                pipeline.graph_factory is not None or self._products_ready(pipeline)
            ):
                return pipeline
        return None

    def run_coordinator(
        self, invoke: Callable[[int, PipelineDescriptor], Generator[StageWait, None, None]],
    ) -> None:
        """Resume ready jobs and admit new ones while others wait at stage boundaries."""
        parked: list[_CoordinatorJob] = []
        try:
            while self.pending or self.executor.running or parked:
                self._collect()
                self._start_processes()
                self._refresh_input_eligibility()
                ready = next((job for job in parked if job.waiting.ready()), None)
                if ready is not None and self.executor.coordinator_ready:
                    if self.on_resume is not None:
                        self.on_resume(ready.pipeline.name)
                    parked.remove(ready)
                    self._advance(ready, parked)
                    continue
                pipeline = self._next_coordinator(bool(parked))
                if pipeline is not None:
                    self.pending.remove(pipeline)
                    self.started += 1
                    job = _CoordinatorJob(pipeline, invoke(self.started, pipeline), copy_context())
                    self._advance(job, parked)
                elif self.pending or self.executor.running or parked:
                    self._wait_for_progress(parked)
        finally:
            with ExitStack() as cleanup:
                for job in parked:
                    cleanup.callback(job.context.run, job.steps.close)

    def _advance(self, job: _CoordinatorJob, parked: list[_CoordinatorJob]) -> None:
        try:
            job.waiting = job.context.run(next, job.steps)
        except StopIteration:
            name = job.pipeline.name
            self.completed.add(name)
            self._finalize(job.pipeline, self.failures.get(name) or self.skips.get(name))
        else:
            parked.append(job)

    def _wait_for_progress(self, parked: list[_CoordinatorJob]) -> None:
        if self.executor.running:
            self._collect(wait=True)
            return
        artifacts = {future for job in parked for future in job.waiting.artifacts}
        # A renderer can temporarily hold the last slot needed by a worker.
        admission_pending = any(p.execution_mode == "process"
                                and set(self._dependencies(p)) <= self.completed
                                and self._products_ready(p) for p in self.pending)
        if artifacts:
            wait(artifacts, return_when=FIRST_COMPLETED, timeout=0.1 if admission_pending else None)
        elif admission_pending:
            self._collect(wait=True)
        else:
            raise RuntimeError("No schedulable pipeline; inspect active dependencies.")
