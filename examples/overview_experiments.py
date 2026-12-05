#!/usr/bin/env python
"""Reproduce the three 2-D experiments of the 2021 overview (#97).

F. Pait, "The Barycenter Method for Direct Optimization: an Overview", arXiv:2102.10467.

The overview reports these experiments qualitatively (figures only, exact arithmetic in
Mathematica). What it does not state, and what we chose here:

- no initial point is given for any experiment: we use the ``X0`` values below;
- it does not say whether ``sigma`` is a standard deviation or a variance: we use it as the
  standard deviation of the curiosity;
- the canoe function is extracted from the overview as
  ``(1 - exp(||x||^2)) * max(||x - c||^2, ||x - d||^2)``, which is unbounded below. We use the
  original definition of Audet & Dennis (SIAM J. Optim. 17(1), 2006, p. 209), with
  ``exp(-||x||^2)``; its minimum is 0 at the origin and it is not differentiable.

Settings per experiment (tests, nu, xi, sigma schedule) are the overview's.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from pybary import Barycenter, schedules


def banana(x):
    return float(100 * (x[0] ** 2 - x[1]) ** 2 + (1 - x[0]) ** 2)


def perturbed_quadratic(x):
    px, py = x
    return float(
        10 * px**2 * (1 + 0.75 * np.cos(70 * px) / 12)
        + np.cos(100 * px) ** 2 / 24
        + 2 * py**2 * (1 + 0.75 * np.cos(70 * py) / 12)
        + np.cos(100 * py) ** 2 / 24
        + 4 * px * py
    )


C_CANOE = np.array([30.0, 40.0])


def canoe(x):
    x = np.asarray(x, dtype=float)
    spread = max(np.sum((x - C_CANOE) ** 2), np.sum((x + C_CANOE) ** 2))
    return float((1 - np.exp(-np.sum(x**2))) * spread)


@dataclass
class Experiment:
    name: str
    f: Callable
    x0: tuple
    tests: int
    nu: float
    xi: float
    sigma: Callable[[int], float]


EXPERIMENTS = [
    Experiment("banana", banana, (-1.2, 1.0), 80, 4.0, 0.6, schedules.linear(2.0, 0.4, 80)),
    Experiment(
        "perturbed quadratic",
        perturbed_quadratic,
        (1.0, 1.0),
        100,
        1.0,
        0.8,
        schedules.geometric(2.4, 0.966),
    ),
    Experiment("canoe", canoe, (1.0, 1.0), 300, 0.8, 0.9, schedules.geometric(1.0, 0.982)),
]


def run(exp: Experiment, seed: int, decay: bool = True) -> Barycenter:
    sigma = exp.sigma if decay else exp.sigma(0)
    opt = Barycenter(exp.x0, nu=exp.nu, zeta=exp.xi, sigma=sigma, rng=seed)
    for _ in range(exp.tests):  # first ask returns x0, so x0 counts as a test
        xs = opt.ask(1)
        opt.tell(xs, [exp.f(xs[0])])
    return opt


def reference_minimum(f: Callable, half_width: float = 1.5, n: int = 1201) -> float:
    """Dense grid minimum around the origin (all three minima lie there)."""
    g = np.linspace(-half_width, half_width, n)
    return float(min(f((a, b)) for a in g[::4] for b in g[::4]))


def summary(seeds: int = 20) -> list[tuple]:
    rows = []
    for exp in EXPERIMENTS:
        for decay in (True, False):
            runs = [run(exp, s, decay) for s in range(seeds)]
            rows.append(
                (
                    exp.name,
                    "schedule" if decay else f"fixed {exp.sigma(0):g}",
                    float(np.median([exp.f(o.xhat) for o in runs])),
                    float(np.median([o.f_best for o in runs])),
                )
            )
    return rows


if __name__ == "__main__":
    print(f"{'experiment':<20} {'sigma':<12} {'median f(xhat)':>15} {'median f_best':>14}")
    for name, sig, fx, fb in summary():
        print(f"{name:<20} {sig:<12} {fx:>15.4g} {fb:>14.4g}")
    print()
    for exp in EXPERIMENTS[1:]:
        print(f"grid minimum near origin, {exp.name}: {reference_minimum(exp.f):.4g}")
    print("banana minimum: 0 at (1, 1)")
