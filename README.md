[![Version](https://img.shields.io/pypi/v/pybary.svg)](https://pypi.python.org/pypi/pybary)
[![python](https://img.shields.io/pypi/pyversions/pybary.svg)](https://pypi.org/project/pybary/)
[![codecov](https://codecov.io/gh/asmove/pybary/branch/main/graph/badge.svg?token=G8TVJ4X32L)](https://codecov.io/gh/asmove/pybary)
[![downloads](https://img.shields.io/pypi/dm/pybary)](https://pypi.org/project/pybary/)
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/asmove/pybary/HEAD)

Pybary
========

![A sniffer optimizer](https://github.com/asmove/pybary/blob/main/images/pybary-tiny.png?raw=true)

Barycenter method for direct (derivative-free) optimization in Python.
Original article: F. Pait, *The Barycenter Method for Direct Optimization*,
[arXiv:1801.10533](https://arxiv.org/abs/1801.10533).

The estimate is the barycenter of the test points `x_i` weighted by `exp(-nu * f(x_i))`.
It is updated recursively with constant memory, and in expectation it moves along the
average gradient of `f` (Theorem 1 of the paper) without ever computing derivatives.
All weights are handled in log scale, so large or very negative objective values are safe.

How to install
----------------

```bash
pip install pybary
```

Requires Python 3.10+ and numpy >= 1.22.

Quick start
-----------

```python
import numpy as np
from pybary import minimize

def f(x):
    return (x[0] - 1) ** 2 + (x[1] + 2) ** 2

res = minimize(f, x0=[0, 0], iterations=5000, xtol=1e-3, rng=0)
res.x        # barycenter estimate
res.x_best   # best evaluated point, res.f_best its value
res.reason   # why it stopped: iterations, max_evals, xtol, patience, callback
```

More examples in [`examples/`](examples): `python examples/example.py`,
`python examples/tracking.py`, or the notebook `examples/example.ipynb`.

API
---

### Functional interface

| Function | Description |
|---|---|
| `bary_batch(oracle, xs, nu=3, lambda_=1)` | Barycenter of given test points (oldest first). |
| `bary_recursive(oracle, x0, nu=3, sigma=0.5, zeta=0, lambda_=1, iterations=1000, rng=None)` | Recursive search; returns `(m, xhat)`. |
| `minimize(oracle, x0, ...)` | Recursive search with stopping criteria, best point, constraints, repeats; returns a `BaryResult`. |

### `Barycenter`: ask/tell

```python
from pybary import Barycenter

opt = Barycenter(x0, nu=3, sigma=0.5, zeta=0, lambda_=1, rng=0, project=None)
for _ in range(200):
    xs = opt.ask(4)                       # first call returns x0 as first point
    opt.tell(xs, [f(x) for x in xs])      # evaluate however/wherever you like
opt.xhat, opt.x_best, opt.f_best, opt.log_m
```

Use it when the oracle is a simulation, a physical experiment or a plant in closed loop,
or to evaluate several points in parallel.

### Parameters

| Parameter | Meaning |
|---|---|
| `nu` | Weight exponent (> 0), or a schedule `nu(n_evals)` from `pybary.schedules`. Larger `nu` concentrates weight on the best points. |
| `sigma` | Standard deviation of the curiosity (exploration); scalar or one value per coordinate. |
| `zeta` | Momentum: curiosity mean is `zeta * (previous barycenter step)`. The paper suggests `0 < zeta < 1` to damp oscillations; `0` is the plain search. |
| `lambda_` | Forgetting factor in `(0, 1]`. Values `< 1` discount old points and let the estimate track a moving optimum (see `examples/tracking.py`). |
| `project` | `None`, a `(lower, upper)` box, or a callable onto a convex set (`pybary.projections.box`, `ball`, `nonnegative`). Test points are projected, so the barycenter (a convex combination) stays feasible. |
| `rng` | Seed or `numpy.random.Generator`. |

### `minimize` stopping criteria

`iterations` (ask/tell rounds), `max_evals` (oracle calls, counting repeats), `xtol`
(`||xhat_t - xhat_{t-window}|| < xtol`), `patience` (no improvement of `f_best` larger than
`ftol` for that many rounds), `callback(optimizer) -> bool`. The paper does not provide a
convergence analysis, so these are practical criteria.

Guidance
--------

### Bias and `nu` schedules

The barycenter is an average, so with objectives that are asymmetric around the minimum it is
pulled toward the flatter side. Two remedies:

- use `res.x_best` (best evaluated point);
- increase `nu` over time. By Laplace's method the barycenter tends to the minimizer as
  `nu -> inf`:

```python
from pybary import minimize, schedules
minimize(f, x0, nu=schedules.geometric(1, 1.005, max_value=200))
```

Weights already accumulated keep the `nu` they were recorded with (the history of `f` is not
stored), which is a heuristic.

### Noisy oracles

With zero-mean measurement noise of variance `s²`, the barycenter bias and variance grow roughly
with `s²` (Theorem 4). Recommendations:

- prefer a **smaller `nu`**: with large `nu`, one lucky low measurement dominates the weights;
- average repeated measurements with `minimize(..., repeats=k)` or `pybary.averaged(oracle, k)`,
  which divides the noise variance by `k` at `k` times the cost.

### Partial evaluation (mini-batch objectives)

For `f(x) = sum_j f_j(x)` where each query evaluates one term, wrap the term function:

```python
from pybary import PartialOracle, minimize
oracle = PartialOracle(lambda x, j: term(x, j), n_terms=100, rng=0)  # returns n_terms * f_j(x)
minimize(oracle, x0, nu=0.5, lambda_=0.99)
```

Each value is an unbiased but noisy estimate of `f`. It works well when the terms are of similar
magnitude; when they differ a lot, the occasional very low term dominates the exponential weights
and the estimate gets stuck. A small `nu` and `lambda_ < 1` help.

### Parallel search

Partial barycenters from independent searches combine exactly by weighted averaging, an
associative and commutative operation:

```python
from concurrent.futures import ProcessPoolExecutor
from pybary import Barycenter, minimize

def run(seed):
    return minimize(f, x0, iterations=2000, rng=seed).optimizer

with ProcessPoolExecutor() as pool:
    parts = list(pool.map(run, range(8)))
best = Barycenter.merge_all(parts)
```

The same `merge` works as a reduce step in Dask, Ray or Spark.

### Gradient estimate

`opt.gradient_estimate()` returns a smoothed gradient estimate from recent test points
(Stein's identity, i.e. Theorem 1 read backwards). It is meant for diagnostics or for handing
over to a local gradient method; it assumes the told points came from `ask`.

Development
-----------

```bash
poetry install
poetry run pytest
pre-commit run --all-files
```
