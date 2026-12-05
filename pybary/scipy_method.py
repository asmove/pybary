"""``scipy.optimize.minimize``-compatible method (#112).

Usage::

    from scipy.optimize import minimize
    from pybary import scipy_method

    res = minimize(fun, x0, method=scipy_method, bounds=[(-5, 5)] * 2,
                   options={"maxfev": 5000, "adapt_sigma": True})

SciPy is optional: without it the result is a ``dict`` subclass with attribute access, like
``scipy.optimize.OptimizeResult``.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np

from .core import minimize

#: SciPy option names mapped to :func:`pybary.minimize` arguments.
OPTION_ALIASES = {"maxiter": "iterations", "maxfev": "max_evals", "xatol": "xtol"}

_STOPPED_BY_BUDGET = ("iterations", "max_evals")


class _Result(dict):
    """Fallback for ``scipy.optimize.OptimizeResult`` when SciPy is not installed."""

    def __getattr__(self, name: str) -> Any:
        try:
            return self[name]
        except KeyError as exc:
            raise AttributeError(name) from exc


def _bounds_to_box(bounds, dim: int):
    if bounds is None:
        return None
    if hasattr(bounds, "lb") and hasattr(bounds, "ub"):  # scipy.optimize.Bounds
        lower = np.broadcast_to(np.asarray(bounds.lb, dtype=float), (dim,))
        upper = np.broadcast_to(np.asarray(bounds.ub, dtype=float), (dim,))
    else:
        pairs = list(bounds)
        if len(pairs) != dim:
            raise ValueError("bounds must have one (lower, upper) pair per coordinate.")
        lower = np.array([-np.inf if lo is None else lo for lo, _ in pairs], dtype=float)
        upper = np.array([np.inf if hi is None else hi for _, hi in pairs], dtype=float)
    return (lower.copy(), upper.copy())


def scipy_method(
    fun: Callable,
    x0,
    args: tuple = (),
    bounds=None,
    callback: Callable | None = None,
    **options,
):
    """Barycenter method with the calling convention of a custom ``scipy`` method.

    ``jac``, ``hess``, ``hessp`` and ``constraints`` are accepted and ignored, except that
    constraints raise an error (only bounds are supported, through the box projection).
    Options ``maxiter``, ``maxfev`` and ``xatol`` map to ``iterations``, ``max_evals`` and
    ``xtol``; any other option goes to :func:`pybary.minimize` (``nu``, ``sigma``,
    ``adapt_sigma``, ``normalize``, ``restarts``, ``rng``...).

    The result's ``x`` is the barycenter estimate and ``fun`` its objective value (one extra
    evaluation, included in ``nfev``); ``x_best``/``f_best`` hold the best evaluated point.
    ``success`` is ``False`` when the run only stopped because the budget ran out.
    """
    for ignored in ("jac", "hess", "hessp"):
        options.pop(ignored, None)
    if options.pop("constraints", None):
        raise ValueError("pybary supports bounds only, not general constraints.")
    kwargs = {OPTION_ALIASES.get(k, k): v for k, v in options.items()}
    if "max_evals" in kwargs and "iterations" not in kwargs:
        kwargs["iterations"] = kwargs["max_evals"]  # let the evaluation budget decide

    x0 = np.asarray(x0, dtype=float).ravel()
    box = _bounds_to_box(bounds, x0.size)
    if box is not None:
        kwargs["project"] = box

    def objective(x):
        return fun(x, *args)

    if callback is not None:
        user_callback = kwargs.pop("callback", None)

        def stop(opt) -> bool:
            try:
                halt = callback(opt.xhat.copy())
            except StopIteration:
                return True
            return bool(halt) or bool(user_callback and user_callback(opt))

        kwargs["callback"] = stop

    res = minimize(objective, x0, **kwargs)
    fun_x = float(objective(res.x))
    success = res.reason not in _STOPPED_BY_BUDGET
    fields = dict(
        x=res.x,
        fun=fun_x,
        nfev=res.n_evals + 1,
        nit=res.nit,
        success=success,
        status=0 if success else 1,
        message=f"stopped by {res.reason}",
        x_best=res.x_best,
        f_best=res.f_best,
        bary_result=res,
    )
    try:
        from scipy.optimize import OptimizeResult
    except ImportError:
        return _Result(fields)
    return OptimizeResult(fields)
