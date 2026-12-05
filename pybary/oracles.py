"""Oracle helpers: noisy and partial evaluation (#85, #86)."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np


def averaged(oracle: Callable, repeats: int) -> Callable:
    """Evaluate ``oracle`` ``repeats`` times per point and return the mean.

    Under zero-mean measurement noise of variance ``s**2``, the barycenter bias and
    variance grow roughly with ``s**2`` (Theorem 4 of the paper). Averaging ``k``
    evaluations divides that variance by ``k`` at ``k`` times the cost.
    """
    if repeats < 1:
        raise ValueError("repeats must be >= 1.")
    if repeats == 1:
        return oracle
    return Averaged(oracle, repeats)


class Averaged:
    """Picklable mean of ``repeats`` oracle calls (works with process pools, #113)."""

    def __init__(self, oracle: Callable, repeats: int):
        self.oracle = oracle
        self.repeats = repeats

    def __call__(self, x) -> float:
        values = [np.asarray(self.oracle(x), dtype=float) for _ in range(self.repeats)]
        return float(np.mean(values))


class PartialOracle:
    """Objective written as a sum of terms, ``f(x) = sum_j f_j(x)``, one term per query.

    Each call evaluates a single term ``term(x, j)`` and returns ``scale * f_j(x)``.
    With the default ``scale = n_terms`` and random term order this is an unbiased
    estimate of ``f(x)`` (mini-batch style). ``order="cyclic"`` visits the terms in turn.

    The paper suggests the complex-``nu`` variant for this setting, since measurements
    taken where the gradient is large are discounted.
    """

    def __init__(
        self,
        term: Callable,
        n_terms: int,
        scale: float | None = None,
        order: str = "random",
        rng=None,
    ):
        if n_terms < 1:
            raise ValueError("n_terms must be >= 1.")
        if order not in ("random", "cyclic"):
            raise ValueError("order must be 'random' or 'cyclic'.")
        self.term = term
        self.n_terms = n_terms
        self.scale = float(n_terms if scale is None else scale)
        self.order = order
        self.rng = np.random.default_rng(rng)
        self.n_calls = 0

    def next_index(self) -> int:
        """Index of the term evaluated by the next call."""
        if self.order == "cyclic":
            return self.n_calls % self.n_terms
        return int(self.rng.integers(self.n_terms))

    def __call__(self, x) -> float:
        j = self.next_index()
        self.n_calls += 1
        return self.scale * float(self.term(x, j))

    def full(self, x) -> float:
        """Exact objective (all terms); useful for reporting, not for the search."""
        return float(sum(self.term(x, j) for j in range(self.n_terms)))
