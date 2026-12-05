"""Projections onto convex feasible sets (#82).

The barycenter is a convex combination of test points. If every test point is projected
onto a convex set, the estimate stays inside that set automatically. Non-convex sets
lose this guarantee.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Optional, Union

import numpy as np

Projection = Callable[[np.ndarray], np.ndarray]
ProjectionLike = Optional[Union[Projection, tuple[object, object]]]


def identity(x: np.ndarray) -> np.ndarray:
    """No constraint."""
    return x


def box(lower=-np.inf, upper=np.inf) -> Projection:
    """Projection onto the box ``lower <= x <= upper`` (scalars or arrays)."""
    lower = np.asarray(lower, dtype=float)
    upper = np.asarray(upper, dtype=float)
    if np.any(lower > upper):
        raise ValueError("Box bounds must satisfy lower <= upper.")

    def project(x: np.ndarray) -> np.ndarray:
        return np.clip(x, lower, upper)

    return project


def nonnegative() -> Projection:
    """Projection onto the nonnegative orthant (required by the complex-nu variant)."""
    return box(0.0, np.inf)


def ball(center, radius: float) -> Projection:
    """Projection onto the Euclidean ball ``||x - center|| <= radius``."""
    center = np.asarray(center, dtype=float)
    if radius < 0:
        raise ValueError("Ball radius must be nonnegative.")

    def project(x: np.ndarray) -> np.ndarray:
        d = x - center
        dist = np.linalg.norm(d)
        return x if dist <= radius else center + d * (radius / dist)

    return project


def make_projection(project: ProjectionLike) -> Projection:
    """Accept ``None``, a ``(lower, upper)`` pair or a callable ``x -> x_feasible``."""
    if project is None:
        return identity
    if callable(project):
        return project
    if isinstance(project, tuple) and len(project) == 2:
        return box(*project)
    raise TypeError("project must be None, a (lower, upper) tuple or a callable.")
