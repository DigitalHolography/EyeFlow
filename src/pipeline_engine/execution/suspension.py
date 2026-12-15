"""Wait at stage boundaries without keeping an output checkpoint open."""

from collections.abc import Generator
from concurrent.futures import FIRST_COMPLETED, Future, wait
from contextlib import closing
from dataclasses import dataclass
from typing import TypeVar

T = TypeVar("T")


@dataclass(frozen=True)
class StageWait:
    products: tuple[Future, ...] = ()
    artifacts: tuple[Future, ...] = ()

    @property
    def futures(self) -> tuple[Future, ...]:
        return (*self.products, *self.artifacts)

    def ready(self) -> bool:
        return any(future.done() for future in self.futures)


def run_to_completion(steps: Generator[StageWait, None, T]) -> T:
    """Drive an invocation when no other coordinator work can be interleaved."""
    with closing(steps):
        while True:
            try:
                pending = next(steps)
            except StopIteration as finished:
                return finished.value
            wait(pending.futures, return_when=FIRST_COMPLETED)
