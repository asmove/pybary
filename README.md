[![Version](https://img.shields.io/pypi/v/pybary.svg)](https://pypi.python.org/pypi/pybary)
[![python](https://img.shields.io/pypi/pyversions/pybary.svg)](https://pypi.org/project/pybary/)
[![codecov](https://codecov.io/gh/asmove/pybary/branch/main/graph/badge.svg?token=G8TVJ4X32L)](https://codecov.io/gh/asmove/pybary)
[![downloads](https://img.shields.io/pypi/dm/pybary)](https://pypi.org/project/pybary/)
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/asmove/pybary/HEAD?labpath=examples%2Fexample.ipynb)
[![docs](https://img.shields.io/badge/docs-asmove.github.io%2Fpybary-blue)](https://asmove.github.io/pybary/)

Pybary
========

![A sniffer optimizer](https://github.com/asmove/pybary/blob/main/images/pybary-tiny.png?raw=true)

<!-- --8<-- [start:intro] -->
Barycenter method for direct (derivative-free) optimization in Python.
Original article: F. Pait, *The Barycenter Method for Direct Optimization*,
[arXiv:1801.10533](https://arxiv.org/abs/1801.10533); overview with experiments:
[arXiv:2102.10467](https://arxiv.org/abs/2102.10467).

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

More examples in [`examples/`](https://github.com/asmove/pybary/tree/main/examples): `python examples/example.py`,
`python examples/tracking.py`, or the notebook `examples/example.ipynb`
([open in Binder](https://mybinder.org/v2/gh/asmove/pybary/HEAD?labpath=examples%2Fexample.ipynb)).
Full documentation: [asmove.github.io/pybary](https://asmove.github.io/pybary/).
<!-- --8<-- [end:intro] -->

<!-- --8<-- [start:guide] -->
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
| `sigma` | Standard deviation of the curiosity (exploration); scalar, one value per coordinate, or a schedule `sigma(n_evals)`. |
| `zeta` | Momentum: curiosity mean is `zeta * (previous barycenter step)`. The paper suggests `0 < zeta < 1` to damp oscillations; `0` is the plain search. |
| `lambda_` | Forgetting factor in `(0, 1]`. Values `< 1` discount old points and let the estimate track a moving optimum (see `examples/tracking.py`). |
| `project` | `None`, a `(lower, upper)` box, or a callable onto a convex set (`pybary.projections.box`, `ball`, `nonnegative`). Test points are projected, so the barycenter (a convex combination) stays feasible. |
| `rng` | Seed or `numpy.random.Generator`. |
| `adapt_covariance`, `cov_scale`, `sigma_min` | Experimental: draw the curiosity from the weighted covariance of the test points (see below). |

### `minimize` stopping criteria

`iterations` (ask/tell rounds), `max_evals` (oracle calls, counting repeats), `xtol`
(`||xhat_t - xhat_{t-window}|| < xtol`), `patience` (no improvement of `f_best` larger than
`ftol` for that many rounds), `callback(optimizer) -> bool`. The paper does not provide a
convergence analysis, so these are practical criteria.

Guidance
--------

### Shrinking the curiosity (`sigma` schedules)

Every experiment in the 2021 overview decays the curiosity over the run, and it is the most
effective extension in our benchmarks (Rosenbrock 30D: 484 to about 30). Pass a schedule:

```python
from pybary import minimize, schedules
minimize(f, x0, sigma=schedules.geometric(0.5, 0.1 ** (1 / 5000)), max_evals=5000)  # 0.5 -> 0.05
minimize(f, x0, sigma=schedules.linear(2.0, 0.4, 80), iterations=80)               # overview's banana
```

Shrinking too fast traps the search (slightly worse on Ackley in high dimension), so tie the
decay to your evaluation budget. `examples/overview_experiments.py` reproduces the overview's three
2-D experiments with and without decay.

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
and the estimate gets stuck. A small `nu` and `lambda_ < 1` help. The paper suggests the
complex-`nu` variant for this setting; in our tests with very heterogeneous terms it instead locks
onto the stationary point of an individual term, so it is not a fix for that case.

### Complex `nu` (stationary phase)

With complex `nu = r + iq`, measurements taken where the gradient is large rotate quickly in phase
and partially cancel, so tests away from critical points count less (Theorem 3). The estimate is
the componentwise modulus of the complex barycenter, which requires nonnegative coordinates:
test points are kept `>= 0` automatically, so shift your variables if needed.

```python
res = minimize(f, x0, nu=1 + 2j)          # x0 >= 0
res.optimizer.eta                          # complex barycenter; res.x == abs(eta)
res.optimizer.n_rejected                   # points rejected because weights cancelled
```

It reduces the typical averaging bias in low dimension, but the complex recursion is numerically
sensitive and has a heavy tail: on a 2-D parabola over 40 seeds, `nu = 1 + 5j` brings the median
error from 0.12 (real `nu = 1`) to 0.02, yet about 1 run in 5 ends far from the minimizer; with
`nu = 1 + 2j` it is 1 run in 40. Prefer a moderate imaginary part, check `res.x_best`, or run
several seeds and compare. Large noise can make it unreliable (the paper warns about this), and it
has no gradient estimate.

### Adaptive covariance (experimental)

`adapt_covariance=True` keeps the weighted covariance `C` of the test points (updated
recursively, and merged exactly by `merge`) and draws the curiosity from
`cov_scale**2 * C + sigma_min**2 * I` after a warm-up of `dim + 1` points. It helps a lot on
curved or ill-conditioned problems (Rosenbrock, Rastrigin in the benchmarks) and hurts on others
(sphere, Ackley in high dimension), so it stays opt-in.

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

<!-- --8<-- [end:guide] -->

Benchmarks
----------

[`benchmarks/run.py`](https://github.com/asmove/pybary/blob/main/benchmarks/run.py) compares the method with Nelder-Mead (SciPy), CMA-ES and
random search on sphere, Rosenbrock, Rastrigin and Ackley (2, 10, 30 dimensions, with and without
noise). Results and observations are in
[`benchmarks/results/RESULTS.md`](https://github.com/asmove/pybary/blob/main/benchmarks/results/RESULTS.md). In short: CMA-ES is stronger
overall, while the barycenter estimate stands out under measurement noise.

```bash
uv sync --group benchmarks
uv run python benchmarks/run.py
```

Development
-----------

The project uses [uv](https://docs.astral.sh/uv/):

```bash
uv sync                          # creates .venv with the package and the dev group
uv run pytest
uv run pre-commit run --all-files
uv run mypy
uv run --group docs mkdocs serve       # documentation at http://127.0.0.1:8000
```

Releases: bump the version and push the tag (`just bump v=patch|minor|major` or
`make bump v=...`). The tag triggers `.github/workflows/release.yaml`, which tests, builds,
publishes to PyPI with trusted publishing and creates the GitHub Release from `CHANGELOG.md`.
