"""Barycenter method for direct (derivative-free) optimization.

Reference: F. Pait, "The Barycenter Method for Direct Optimization", arXiv:1801.10533.

The barycenter of the test points ``x_i`` is weighted by ``exp(-nu * f(x_i))``.
All weights are handled in log scale, so large or very negative objective values
do not underflow/overflow.
"""

from __future__ import annotations

import numpy as np

DEFAULT_NU = 3
DEFAULT_LAMBDA = 1
DEFAULT_SIGMA = 0.5
DEFAULT_ZETA = 0
DEFAULT_ITERATION_COUNT = 1000

SCALAR_ERROR = "Oracle function must evaluate as a scalar value."


def _scalar(value) -> float:
    """Convert an oracle output to float, accepting any real numeric scalar."""
    arr = np.asarray(value)
    if arr.ndim != 0 or not np.issubdtype(arr.dtype, np.number):
        raise ValueError(SCALAR_ERROR)
    if np.iscomplexobj(arr):
        raise ValueError(SCALAR_ERROR)
    return float(arr)


def _log_lambda(lambda_: float) -> float:
    if not 0 < lambda_ <= 1:
        raise ValueError("Forgetting factor lambda_ must satisfy 0 < lambda_ <= 1.")
    return float(np.log(lambda_))


def bary_batch(oracle, xs, nu=DEFAULT_NU, lambda_=DEFAULT_LAMBDA):
    """
    Batch barycenter algorithm for direct optimization.

    In:
      - oracle  [function]           : scalar map, e.g. ``lambda x: numpy.linalg.norm(x)``
      - xs      [array (N, n)]       : test points, oldest first
      - nu      [float]              : positive weight exponent
      - lambda_ [float]              : forgetting factor in (0, 1]; point ``i`` of ``N``
                                       is discounted by ``lambda_ ** (N - 1 - i)``
    Out:
      - xhat    [np.ndarray (n,)]    : barycenter position
    """
    xs = np.asarray(xs, dtype=float)
    if xs.ndim == 1:
        xs = xs[:, None]
    n_points = len(xs)
    ages = np.arange(n_points - 1, -1, -1)
    log_w = np.array([-nu * _scalar(oracle(x)) for x in xs]) + ages * _log_lambda(lambda_)
    log_w -= log_w.max()  # LogSumExp shift: largest weight becomes 1
    weights = np.exp(log_w)
    return weights @ xs / weights.sum()


def bary_recursive(
    oracle,
    x0,
    nu=DEFAULT_NU,
    sigma=DEFAULT_SIGMA,
    zeta=DEFAULT_ZETA,
    lambda_=DEFAULT_LAMBDA,
    iterations=DEFAULT_ITERATION_COUNT,
    rng=None,
):
    """
    Recursive barycenter algorithm for direct optimization.

    ``x0`` is the first test point. Each iteration probes ``xhat + z`` with curiosity
    ``z ~ N(zeta * dxhat, sigma**2 I)``, where ``dxhat`` is the previous barycenter step
    (paper: ``0 < zeta < 1`` damps oscillations, ``zeta = 0`` is the plain search).

    In:
      - oracle     [function]  : scalar map, e.g. ``lambda x: numpy.linalg.norm(x)``
      - x0         [array]     : initial point (also the first test point)
      - nu         [float]     : positive weight exponent
      - sigma      [float]     : standard deviation of the curiosity
      - zeta       [float]     : momentum factor applied to the previous step
      - lambda_    [float]     : forgetting factor in (0, 1]
      - iterations [int]       : number of probes after ``x0``
      - rng        [int | np.random.Generator | None] : seed or generator

    Out:
      - m          [float]          : cumulative weight (may be ``inf`` for very negative f)
      - xhat       [np.ndarray (n,)]: barycenter position, same shape as ``x0`` flattened
    """
    rng = np.random.default_rng(rng)
    log_lambda = _log_lambda(lambda_)
    xhat = np.asarray(x0, dtype=float).ravel()

    log_m = -nu * _scalar(oracle(xhat))
    step = np.zeros_like(xhat)

    for _ in range(iterations):
        curiosity = rng.normal(zeta * step, sigma, size=xhat.shape)
        log_w = -nu * _scalar(oracle(xhat + curiosity))
        log_m = np.logaddexp(log_lambda + log_m, log_w)
        step = curiosity * np.exp(log_w - log_m)  # w / m_n, always in [0, 1]
        xhat = xhat + step

    with np.errstate(over="ignore"):
        return float(np.exp(log_m)), xhat
