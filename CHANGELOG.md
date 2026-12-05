# Changelog

## Unreleased

### Added
- `Barycenter.ess`: Kish's effective sample size of the weights, tracked recursively and merged
  exactly; `min_ess` stopping criterion in `minimize` (#108).
- `normalize=True`: scale-invariant weights `exp(-nu (f - f0) / s)` with `s` frozen after
  `norm_window` evaluations; the search is exactly invariant to `f -> a f + b` (#109).
- `adapt_sigma=True`: automatic curiosity scale with a 1/5 success rule against the weighted mean
  value `fbar` (#110).
- `minimize(..., restarts=k)` with `restart_from="best"|"perturbed"`, `restart_sigma_factor`,
  `restart_sigma_max`; `BaryResult.runs` summarizes each run (#111).
- Benchmark variants `bary+auto-sigma`, `bary+norm+auto`, `bary+norm+auto+restarts`.
- `scipy_method`: custom method for `scipy.optimize.minimize` returning an `OptimizeResult`, with
  `args`, bounds (box projection), callbacks and option aliases (#112).
- `parallel_minimize` (independent searches in a process pool, merged) and
  `minimize(..., map=...)` to evaluate each batch in parallel; `averaged` is now picklable (#113).
- `examples/adaptive_control.py`: direct adaptive control with a drifting plant, the application
  proposed in the overview (#114).
- `complex_estimator="real"`: complex `nu` with `xhat = Re(eta)`, translation-equivariant and
  without the `x >= 0` requirement (#119).
- `adapt_phase=True`: complex `nu` with `Im(nu)` read as a target and the imaginary part set to
  `Im(nu) / sd_w(f)` (weighted spread of the objective), which removes the high-dimensional
  collapse (#118).
- Convergence theory for real `nu` (`docs/convergence.md`): exact drift for any measurable `f`
  (ascent on `exp(-nu f) * Gaussian`), self-normalized steps, logarithmic travel budget, a.s.
  convergence of the smoothed gradient, the limit as a mode of the blurred Boltzmann density,
  and a closed-form bias law (#123).
- Critical review of the article's claims on complex `nu` (`docs/complex_nu.md`): 13 statements
  tested, with verdicts and evidence; new experiments on Theorem 3's sampling model, evaluation
  locations, the Im/Re rule across scales, partial evaluation, parallel merges and asymmetry.
- `benchmarks/run.py --methods ...` reruns selected methods and merges them into the results.
- Analysis of the complex-`nu` variant (`docs/complex_nu.md`, `benchmarks/complex_nu_analysis.py`):
  closed-form discount and phase-coherence formulas for Gaussian curiosity, the dimension
  scaling `Im(nu) ~ 1/sqrt(dim)`, bias, estimator, noise and guard experiments (#117).

### Fixed
- Complex `nu`: the default `cancel_tol` is now 0.5. Near-cancelling weights made the complex
  barycenter blow up and sent about 1 run in 5 far from the minimizer with `nu = 1 + 5j`; the guard
  removes these failures (#106).

## 0.3.0

### Fixed
- The example notebook works again on the current API and on Binder; a test executes it (#103).
- The complex-`nu` test asserted on 5 lucky seeds; it now checks median and failure rate, and the
  heavy tail of the variant is documented (#106).
- `bary_recursive` no longer turns the estimate into a `(1, n)` array; index-based oracles work (#72).
- Weights are computed in log scale (LogSumExp), so large or very negative objective values no
  longer produce `nan` or `ZeroDivisionError` (#73).
- Oracle outputs accept any real numeric scalar (`int`, `np.float32`, 0-d arrays) and are
  validated without an extra oracle call (#74).
- `x0` is now the first test point instead of being discarded (#75).

### Changed
- Build and dependency management moved from Poetry to [uv](https://docs.astral.sh/uv/):
  PEP 621 metadata, PEP 735 dependency groups (`dev`, `benchmarks`), `uv.lock`, and the
  `uv_build` backend. `requirements_dev.txt` was removed; `requirements.txt` stays for Binder.
- **Behavior change:** the curiosity mean is now `+zeta * (previous barycenter step)`, as in the
  paper (`0 < zeta < 1` damps oscillations). It was `-zeta * step` before. Runs with the default
  `zeta = 0` are unaffected (#77).
- Supports Python 3.10+ (3.9 reached end of life) and numpy >= 1.22 (including numpy 2.x); the exact `numpy==1.24.1` pin and
  the `<3.12` cap were removed (#76).

### Added
- `Barycenter` class with an ask/tell interface; `bary_recursive` and `bary_batch` are now thin
  wrappers over it (#79).
- `minimize()` returning a `BaryResult` with the best evaluated point `x_best`/`f_best` (#80)
  and stopping criteria `max_evals`, `xtol`, `patience`, `callback` (#83).
- `nu` accepts a schedule `nu(n_evals)`; `pybary.schedules` with `linear`, `geometric`,
  `constant` (#81).
- `project=` for convex constraints; `pybary.projections` with `box`, `ball`, `nonnegative` (#82).
- `Barycenter.merge` / `merge_all` to combine independent searches (#84).
- `repeats=` in `minimize` and `pybary.averaged` for noisy oracles; README guidance on `nu` (#85).
- `PartialOracle` for objectives written as sums of terms (#86).
- `examples/tracking.py`: tracking a moving optimum with the forgetting factor (#87).
- `Barycenter.gradient_estimate()` via Stein's identity (#89).
- Complex `nu` (stationary-phase variant): componentwise modulus of the complex barycenter,
  nonnegative test points, cancellation guard, exact merge before the modulus (#88).
- Experimental `adapt_covariance` with recursive weighted covariance (#90).
- Benchmark suite in `benchmarks/` with results (#91).
- `sigma` accepts a schedule `sigma(n_evals)`; the gradient estimate uses the sigma of each
  point's `ask` (#96).
- `examples/overview_experiments.py` reproducing the three experiments of the 2021 overview
  (#97).
- Benchmark variants `bary+momentum` and `bary+sigma-decay`; observations kept in
  `benchmarks/OBSERVATIONS.md` (#98).
- Release workflow: tags `v*` are tested, built, published to PyPI with trusted publishing, and
  released on GitHub with the changelog section (#101).
- CI job testing the lowest declared dependency versions (numpy 1.22 on Python 3.10) (#102).
- `py.typed` marker and mypy in CI (#104).
- Documentation site (MkDocs Material + mkdocstrings) deployed to GitHub Pages (#105).

### Added (fixes phase)
- `rng` parameter (seed or `numpy.random.Generator`) in `bary_recursive` (#78).
- `lambda_` (forgetting factor) in `bary_batch`, matching what its docstring described (#78).
