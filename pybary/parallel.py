"""Parallel search (#113).

Independent barycenter searches combine exactly by weighted averaging (``Barycenter.merge``),
so they can run in separate processes and be reduced at the end.
"""

from __future__ import annotations

import os
from collections.abc import Callable
from concurrent.futures import Executor, ProcessPoolExecutor
from dataclasses import dataclass
from typing import Any

import numpy as np

from .core import Barycenter, BaryResult, RunSummary, minimize


@dataclass
class _Job:
    oracle: Callable
    x0: Any
    seed: int
    kwargs: dict

    def __call__(self) -> BaryResult:
        return minimize(self.oracle, self.x0, rng=self.seed, **self.kwargs)


def _execute(job: _Job) -> BaryResult:
    return job()


def parallel_minimize(
    oracle: Callable,
    x0,
    *,
    n_runs: int | None = None,
    n_workers: int | None = None,
    executor: Executor | None = None,
    rng=None,
    **kwargs,
) -> BaryResult:
    """Run ``n_runs`` independent searches in parallel and merge them.

    Each run calls :func:`pybary.minimize` with its own seed (spawned from ``rng``) and the
    remaining keyword arguments; the optimizers are then combined with
    :meth:`Barycenter.merge_all`. The returned ``x`` is the merged barycenter, ``x_best`` the
    best point of all runs, ``n_evals`` and ``nit`` the totals, and ``runs`` one summary per
    run.

    Parameters
    ----------
    oracle : callable
        Objective; must be picklable (a module-level function) for process pools.
    x0 : array_like
        Initial point shared by all runs.
    n_runs : int, optional
        Number of independent searches (default: ``n_workers`` or the CPU count).
    n_workers : int, optional
        Processes of the default ``ProcessPoolExecutor``.
    executor : concurrent.futures.Executor, optional
        Any executor (threads, processes, Dask's ``Client.get_executor()``...). When given,
        ``n_workers`` is ignored and the executor is not shut down.
    rng : int, numpy.random.SeedSequence or None
        Seed for the per-run seeds, for reproducibility.

    Notes
    -----
    Merging averages the runs' barycenters. With restarts or on multimodal functions the runs
    may sit in different basins; then ``x_best`` (or the best run in ``runs``) is usually the
    better answer.
    """
    if n_runs is None:
        n_runs = n_workers or os.cpu_count() or 1
    if n_runs < 1:
        raise ValueError("n_runs must be >= 1.")
    seq = rng if isinstance(rng, np.random.SeedSequence) else np.random.SeedSequence(rng)
    seeds = [int(s.generate_state(1)[0]) for s in seq.spawn(n_runs)]
    jobs = [_Job(oracle, x0, seed, kwargs) for seed in seeds]

    if executor is None:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            results = list(pool.map(_execute, jobs))
    else:
        results = list(executor.map(_execute, jobs))

    merged: Barycenter = Barycenter.merge_all(r.optimizer for r in results)
    best = min(results, key=lambda r: r.f_best)
    runs: list[RunSummary] = [run for r in results for run in r.runs]
    return BaryResult(
        x=merged.xhat.copy(),
        x_best=None if best.x_best is None else best.x_best.copy(),
        f_best=best.f_best,
        n_evals=sum(r.n_evals for r in results),
        nit=sum(r.nit for r in results),
        log_m=float(merged.log_m),
        reason="merged",
        optimizer=merged,
        runs=runs,
    )
