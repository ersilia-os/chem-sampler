"""Where models run: every model call goes through the current executor.

By default (`LocalExecutor`) each call runs here, one after another, as it is
made. `chemsampler.hpc.SlurmExecutor` instead sends every call to a cluster as a
job: the models of one step of a round (`stage`) are called in parallel through
`map`, so their jobs run at the same time. Each call is about one seed
(`for_seed`): a job is always one seed and one model.
"""

import contextlib
import threading
import time
from dataclasses import dataclass

import pandas as pd

from .utils import progress


@dataclass(frozen=True)
class Ran:
    """What a model call returned, and how long the model itself ran."""

    table: pd.DataFrame
    elapsed: float


class LocalExecutor:
    """
    Run every model here, one call at a time (chemsampler's default), from its
    image in `folder` (default: `$CHEMSAMPLER_HOME/sif`, read at each call).
    """

    def __init__(self, folder=None):
        self.folder = folder

    def images(self):
        """The folder the images are read from."""
        from . import store

        return self.folder if self.folder is not None else store.local_sif()

    def map(self, function, items) -> list:
        """`function` applied to each item, in order, one after another."""
        return [function(item) for item in items]

    def run_model(self, model, smiles_list: list[str]) -> Ran:
        """Run a Hub model's image on the SMILES (see `HubModel`)."""
        start = time.monotonic()
        table = model.run_here(smiles_list, self.images())
        return Ran(table, time.monotonic() - start)

    @contextlib.contextmanager
    def stage(self, label: str):
        """Name a step of a round, shown on the terminal while its models run."""
        progress.Progress().show(f"{label}...")
        try:
            yield
        finally:
            progress.clear()


_LOCAL = LocalExecutor()
# A plain module setting, not a context variable: the worker threads of
# `SlurmExecutor.map` must see the executor that started them.
_current = None


def current():
    """The executor model calls go through now."""
    return _current or _LOCAL


@contextlib.contextmanager
def use(executor):
    """Send every model call made inside the block through `executor`."""
    global _current
    previous, _current = _current, executor
    try:
        yield executor
    finally:
        _current = previous


_seed = threading.local()  # each call of a `map` may be in a thread of its own


@contextlib.contextmanager
def for_seed(seed: str):
    """Say which seed (`s0`) the model calls inside the block are about."""
    previous, _seed.id = seed_id(), seed
    try:
        yield
    finally:
        _seed.id = previous


def seed_id() -> str | None:
    """The seed the calls made here are about, if any (see `for_seed`)."""
    return getattr(_seed, "id", None)


def call_name(model_id: str) -> str:
    """A model call as the log names it: `eos9p57`, or `eos9p57 on s0`."""
    seed = seed_id()
    return model_id if seed is None else f"{model_id} on {seed}"


def stage(label: str):
    """Name the step of a round the model calls inside the block belong to."""
    return current().stage(label)
