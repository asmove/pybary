#!/usr/bin/env python
"""Minimal pybary examples: functional API, minimize() and ask/tell."""

from __future__ import annotations

import numpy as np

from pybary import Barycenter, bary_batch, bary_recursive, minimize


def oracle(x):
    return float(np.sum((np.asarray(x) - np.array([1.0, -2.0])) ** 2))


x0 = np.array([0.0, 0.0])

# Batch barycenter of random test points
xs = np.random.default_rng(0).normal(0, 2, size=(1000, 2))
print("Batch     :", bary_batch(oracle, xs, nu=5))

# Recursive barycenter (original functional API)
_, xhat = bary_recursive(oracle, x0, nu=5, sigma=0.5, iterations=1000, rng=0)
print("Recursive :", xhat)

# minimize(): stopping criteria, best point, constraints
res = minimize(oracle, x0, iterations=5000, xtol=1e-3, project=(-1.5, 1.5), rng=0)
print("minimize  :", res.x, "best:", res.x_best, f"({res.reason}, {res.n_evals} evals)")

# ask/tell: you decide when and how the oracle is evaluated
opt = Barycenter(x0, nu=5, sigma=0.5, rng=0)
for _ in range(200):
    points = opt.ask(4)
    opt.tell(points, [oracle(p) for p in points])
print("ask/tell  :", opt.xhat)
