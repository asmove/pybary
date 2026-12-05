#!/usr/bin/env python
"""Tracking a time-varying optimum with the forgetting factor (#87).

The objective is f_t(x) = ||x - c(t)||^2, whose minimizer c(t) moves on a circle.
With lambda_ = 1 the cumulative weight m keeps growing, so each new test point moves
the barycenter less and less and the estimate falls behind. With lambda_ < 1 old
measurements are discounted and the estimate keeps up with the moving target.
"""

from __future__ import annotations

import numpy as np

from pybary import Barycenter


def center(t: int) -> np.ndarray:
    angle = 2 * np.pi * t / 2000
    return 3 * np.array([np.cos(angle), np.sin(angle)])


def tracking_error(lambda_: float, steps: int = 4000, seed: int = 0) -> float:
    opt = Barycenter(center(0), nu=2.0, sigma=0.3, lambda_=lambda_, rng=seed)
    errors = []
    for t in range(steps):
        x = opt.ask(1)
        opt.tell(x, [float(np.sum((x[0] - center(t)) ** 2))])
        errors.append(np.linalg.norm(opt.xhat - center(t)))
    return float(np.mean(errors[steps // 2 :]))  # steady state


if __name__ == "__main__":
    for lam in (1.0, 0.99, 0.95, 0.9):
        print(f"lambda_ = {lam:<5} mean tracking error = {tracking_error(lam):.3f}")
