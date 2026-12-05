"""Functional interface (backwards compatible) built on :class:`pybary.core.Barycenter`."""

from __future__ import annotations

import numpy as np

from .core import Barycenter, _scalar  # noqa: F401  (_scalar kept for compatibility)

DEFAULT_NU = 3
DEFAULT_LAMBDA = 1
DEFAULT_SIGMA = 0.5
DEFAULT_ZETA = 0
DEFAULT_ITERATION_COUNT = 1000


def bary_batch(oracle, xs, nu=DEFAULT_NU, lambda_=DEFAULT_LAMBDA):
    """
    Batch barycenter algorithm for direct optimization.

    In:
      - oracle  [function]        : scalar map, e.g. ``lambda x: numpy.linalg.norm(x)``
      - xs      [array (N, n)]    : test points, oldest first
      - nu      [float]           : positive weight exponent
      - lambda_ [float]           : forgetting factor in (0, 1]; point ``i`` of ``N``
                                    is discounted by ``lambda_ ** (N - 1 - i)``
    Out:
      - xhat    [np.ndarray (n,)] : barycenter position
    """
    xs = np.asarray(xs, dtype=float)
    if xs.ndim == 1:
        xs = xs[:, None]
    opt = Barycenter(xs[0], nu=nu, lambda_=lambda_)
    opt.tell(xs, [oracle(x) for x in xs])
    return opt.xhat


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

    For more control (stopping criteria, constraints, best point, schedules) use
    :func:`pybary.minimize` or :class:`pybary.Barycenter`.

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
      - xhat       [np.ndarray (n,)]: barycenter position
    """
    opt = Barycenter(x0, nu=nu, sigma=sigma, zeta=zeta, lambda_=lambda_, rng=rng)
    for _ in range(iterations + 1):  # first ask returns x0
        xs = opt.ask(1)
        opt.tell(xs, [oracle(xs[0])])
    return opt.m, opt.xhat
