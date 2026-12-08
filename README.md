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
| `minimize(oracle, x0, ...)` | Recursive search with stopping criteria, best point, constraints, repeats, restarts; returns a `BaryResult`. |
| `parallel_minimize(oracle, x0, n_runs=...)` | Independent searches in parallel processes, merged into one `BaryResult`. |
| `scipy_method` | Custom method for `scipy.optimize.minimize`. |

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
| `adapt_sigma`, `success_target` | Automatic curiosity scale with a success rule (see below). The recommended starting point. |
| `normalize`, `norm_window` | Scale-invariant weights: the search is identical for `f` and `a*f + b` (see below). |
| `adapt_covariance`, `cov_scale`, `sigma_min` | Experimental: draw the curiosity from the weighted covariance of the test points (see below). |
| `cancel_tol` | Complex `nu` only: guard against cancelling weights (see below). |

### `minimize` stopping criteria

`iterations` (ask/tell rounds per run), `max_evals` (oracle calls, counting repeats, over all
runs), `xtol` (`||xhat_t - xhat_{t-window}|| < xtol`), `patience` (no improvement of `f_best`
larger than `ftol` for that many rounds), `min_ess` (the effective sample size of the weights
fell below this value), `callback(optimizer) -> bool`. The paper does not provide a convergence
analysis, so these are practical criteria. With `restarts=k`, a run stopped by stagnation is
followed by a new one (see below); `res.runs` summarizes each run.

Guidance
--------

### Recommended settings

`adapt_sigma=True` is the best general-purpose setting in the benchmarks, with no tuning:

```python
minimize(f, x0, adapt_sigma=True, nu=1.0, max_evals=5000)
```

A success rule adjusts `sigma` after every evaluation: a test point is a *success* when its value
is below `fbar`, the barycenter's weighted mean value. `sigma` grows after successes and shrinks
after failures so that about `success_target` (1/5) of the points succeed. In the benchmarks it
matches a hand-tuned sigma decay on Rosenbrock 30D and is the best method overall on noisy
Rosenbrock 10D.

Add `normalize=True` (with `nu` around 30) when the scale of `f` is unknown, and perturbed restarts
for multimodal functions:

```python
minimize(f, x0, adapt_sigma=True, normalize=True, nu=30.0,
         restarts=50, restart_from="perturbed", restart_sigma_factor=2.0, max_evals=20_000)
```

### Scale-invariant weights (`normalize`)

Without normalization the weights `exp(-nu f)` depend on the units of `f`: multiplying `f` by 100
is the same as multiplying `nu` by 100. With `normalize=True` the weights are
`exp(-nu (f - f0) / s)`, where `f0` is the first value and `s` the standard deviation of the first
`norm_window` values, then frozen. The search is then exactly the same for `f` and `a * f + b`
(`a > 0`), and `nu` is dimensionless (about 30 worked across the benchmark functions). The scale
is frozen on purpose: a scale that keeps changing makes weights from different moments of the run
incomparable, and in tests that was much worse. In 2D the initial values can dominate the scale and
make the weights too flat; there, prefer plain `adapt_sigma` or a larger `nu`.

### Effective sample size

`opt.ess` is Kish's effective sample size of the weights, `(sum w)^2 / sum w^2`: about the
number of test points that really contribute to the barycenter. It is `n` for equal weights and 1
when one point dominates, and serves as a diagnostic and as the `min_ess` stopping criterion.

### Restarts

`minimize(..., restarts=k)` starts a new run when one stops by stagnation (`patience`, `xtol` or
`min_ess`; default `patience = 30 * dim`). Runs are not merged, since they may sit in different
basins; the result comes from the run that found the best point.

- `restart_from="best"` (default, `restart_sigma_factor=1`) restarts at the best point, which
  resets the accumulated weights; it helps on curved valleys such as Rosenbrock.
- `restart_from="perturbed"` with `restart_sigma_factor=2` starts each new run at the best point
  plus noise of growing scale (capped by `restart_sigma_max`), to leave the current basin. It is
  the clearest gain on multimodal functions (Ackley 10D: 6.5 to 0.025 in the benchmarks).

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

The [convergence theory page](https://asmove.github.io/pybary/convergence/) explains why: with a
fixed `sigma` the distance the estimate can travel grows only like `sigma * sqrt(dim) * log(n)`.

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
res = minimize(f, x0, nu=1 + 2j)          # paper: x0 >= 0, res.x == abs(eta)
res = minimize(f, x0, nu=1 + 1j, adapt_phase=True, complex_estimator="real")  # recommended
res.optimizer.eta                          # complex barycenter
res.optimizer.n_rejected                   # points rejected because weights cancelled
```

`complex_estimator="real"` uses `Re(eta)`, which needs no sign constraint and no shift of the
variables. `adapt_phase=True` reads `Im(nu)` as a dimensionless target and sets the imaginary part
to `Im(nu) / sd_w(f)`, the `|w|`-weighted spread of the objective values, so the phases stay
coherent in any dimension (the sphere in 30-D went from 8.04 to 0.045 in the benchmarks).

It reduces the typical averaging bias in low dimension. The complex weights can nearly cancel:
then `eta = sum w x / sum w` blows up and throws the estimate far away. The `cancel_tol` guard
(default 0.5) rejects a test point when adding its weight would leave less than half of the summed
magnitudes. On a 2-D parabola over 40 seeds, it brought the runs that end far from the minimizer
from 8 to 0 with `nu = 1 + 5j` (and from 13 to 1 with `1 + 10j`) while improving the median error,
and it rejects only a handful of points. With a fixed imaginary part the variant collapses in high
dimension. Large noise can make it unreliable (the paper warns about this), and it has no gradient
estimate. The [analysis page](https://asmove.github.io/pybary/complex_nu/) derives the discount
and coherence formulas behind these rules.

### Adaptive covariance (experimental)

`adapt_covariance=True` keeps the weighted covariance `C` of the test points (updated
recursively, and merged exactly by `merge`) and draws the curiosity from
`cov_scale**2 * C + sigma_min**2 * I` after a warm-up of `dim + 1` points. It helps a lot on
curved or ill-conditioned problems (Rosenbrock, Rastrigin in the benchmarks) and hurts on others
(sphere, Ackley in high dimension), so it stays opt-in.

### Parallel search

Partial barycenters from independent searches combine exactly by weighted averaging, an
associative and commutative operation. `parallel_minimize` runs independent searches in a
process pool (or any `concurrent.futures` executor) and merges them:

```python
from pybary import parallel_minimize

res = parallel_minimize(f, x0, n_runs=8, iterations=2000, adapt_sigma=True, rng=0)
res.x        # merged barycenter
res.x_best   # best point of all runs; res.runs has one summary per run
```

For an expensive oracle, evaluate the points of each batch in parallel instead:

```python
from concurrent.futures import ProcessPoolExecutor
from pybary import minimize

with ProcessPoolExecutor() as pool:
    res = minimize(f, x0, batch_size=8, map=pool.map, max_evals=4000)
```

`f` must be picklable (a module-level function, not a lambda) for process pools. The same
`Barycenter.merge` works as a reduce step in Dask, Ray or Spark. Merging averages the runs, so on
multimodal problems, where runs may end in different basins, prefer `res.x_best`.

### SciPy interface

`scipy_method` plugs the barycenter method into `scipy.optimize.minimize`:

```python
from scipy.optimize import minimize
from pybary import scipy_method

res = minimize(f, x0, method=scipy_method, bounds=[(-5, 5)] * len(x0),
               options={"maxfev": 5000, "adapt_sigma": True, "rng": 0})
res.x, res.fun, res.nfev, res.success, res.message
```

`maxiter`, `maxfev` and `xatol` map to `iterations`, `max_evals` and `xtol`; any other option
goes to `pybary.minimize`. Bounds become the box projection; general constraints are not
supported. `res.fun` is the value at the barycenter estimate (one extra evaluation), and
`res.x_best`/`res.f_best` hold the best evaluated point. SciPy is optional.

### Adaptive control

The overview proposes direct adaptive control as the method's main application: tuning a
controller from cost measurements alone while the plant drifts.
`examples/adaptive_control.py` tunes the gain of a drifting first-order plant online, one closed-loop
episode per test point. With `lambda_ = 0.95` the estimate follows the optimal gain (mean error
0.04); with `lambda_ = 1` it keeps averaging over the whole history and falls behind (0.23).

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
