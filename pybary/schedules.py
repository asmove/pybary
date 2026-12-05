"""Schedules for the weight exponent ``nu`` (#81) and the curiosity ``sigma`` (#96).

A schedule is any callable ``value(n_evals) -> float``; the helpers below work for both.

- ``nu``: by Laplace's method the barycenter tends to the minimizer as ``nu -> inf``, so
  increasing ``nu`` over time reduces the averaging bias.
- ``sigma``: shrinking the curiosity over time is what every experiment of the 2021 overview
  (arXiv:2102.10467) does, e.g. ``linear(2, 0.4, 80)``, ``geometric(2.4, 0.966)`` or
  ``geometric(1, 0.982)``.

Note for ``nu``: weights already accumulated keep the ``nu`` that was current when they were
recorded; only new test points use the new value. This is a heuristic (the history of
objective values is not stored to reweight past points).
"""

from __future__ import annotations

from collections.abc import Callable

Schedule = Callable[[int], float]


def constant(value: float) -> Schedule:
    """Always ``value``."""
    return lambda n: float(value)


def linear(start: float, stop: float, n_evals: int) -> Schedule:
    """Go linearly from ``start`` to ``stop`` over ``n_evals`` evaluations, then stay."""
    if n_evals <= 0:
        raise ValueError("n_evals must be positive.")

    def schedule(n: int) -> float:
        t = min(max(n, 0) / n_evals, 1.0)
        return start + (stop - start) * t

    return schedule


def geometric(start: float, factor: float, max_value: float | None = None) -> Schedule:
    """``start * factor**n``, optionally capped at ``max_value``."""
    if start <= 0 or factor <= 0:
        raise ValueError("start and factor must be positive.")

    def schedule(n: int) -> float:
        value = start * factor ** max(n, 0)
        return value if max_value is None else min(value, max_value)

    return schedule
