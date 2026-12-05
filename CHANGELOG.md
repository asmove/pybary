# Changelog

## Unreleased

### Fixed
- `bary_recursive` no longer turns the estimate into a `(1, n)` array; index-based oracles work (#72).
- Weights are computed in log scale (LogSumExp), so large or very negative objective values no
  longer produce `nan` or `ZeroDivisionError` (#73).
- Oracle outputs accept any real numeric scalar (`int`, `np.float32`, 0-d arrays) and are
  validated without an extra oracle call (#74).
- `x0` is now the first test point instead of being discarded (#75).

### Changed
- **Behavior change:** the curiosity mean is now `+zeta * (previous barycenter step)`, as in the
  paper (`0 < zeta < 1` damps oscillations). It was `-zeta * step` before. Runs with the default
  `zeta = 0` are unaffected (#77).
- Supports Python 3.10+ (3.9 reached end of life) and numpy >= 1.22 (including numpy 2.x); the exact `numpy==1.24.1` pin and
  the `<3.12` cap were removed (#76).

### Added
- `rng` parameter (seed or `numpy.random.Generator`) in `bary_recursive` (#78).
- `lambda_` (forgetting factor) in `bary_batch`, matching what its docstring described (#78).
