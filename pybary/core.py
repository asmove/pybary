"""Stateful barycenter optimizer with an ask/tell interface (#79).

Reference: F. Pait, "The Barycenter Method for Direct Optimization", arXiv:1801.10533.

Real ``nu`` (weights in log scale):

    log_m_n = logaddexp(log(lambda) + log_m_{n-1}, -nu * f(x_n))
    xhat_n  = xhat_{n-1} + (w_n / m_n) * (x_n - xhat_{n-1})

Complex ``nu`` (stationary phase, #88): the complex barycenter

    eta_n = sum_i x_i exp(-nu f(x_i)) / sum_i exp(-nu f(x_i))

is updated recursively and the estimate is its componentwise modulus,
``xhat = |eta|``, which requires nonnegative coordinates.

Test points are ``xhat + z`` with curiosity ``z ~ N(zeta * dxhat, Sigma)``, where
``dxhat`` is the barycenter change produced by the previous ``tell`` and
``Sigma = sigma**2 I`` (or an adapted covariance, #90).
"""

from __future__ import annotations

import copy
from collections import deque
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from functools import reduce
from typing import Union

import numpy as np

from .oracles import averaged
from .projections import ProjectionLike, make_projection

SCALAR_ERROR = "Oracle function must evaluate as a scalar value."

NuLike = Union[float, complex, Callable[[int], Union[float, complex]]]


def _scalar(value) -> float:
    """Convert an oracle output to float, accepting any real numeric scalar (#74)."""
    arr = np.asarray(value)
    if arr.ndim != 0 or not np.issubdtype(arr.dtype, np.number) or np.iscomplexobj(arr):
        raise ValueError(SCALAR_ERROR)
    return float(arr)


def _log_lambda(lambda_: float) -> float:
    if not 0 < lambda_ <= 1:
        raise ValueError("Forgetting factor lambda_ must satisfy 0 < lambda_ <= 1.")
    return float(np.log(lambda_))


def _nonnegative(project: Callable) -> Callable:
    def wrapped(x):
        return np.maximum(project(x), 0.0)

    return wrapped


class Barycenter:
    """Recursive barycenter optimizer.

    Parameters
    ----------
    x0 : array_like
        Initial point. The first ``ask`` returns it as the first test point.
    nu : float, complex or callable
        Weight exponent with positive real part, or a schedule ``nu(n_evals)``
        (see ``pybary.schedules``). A complex value selects the stationary-phase
        variant (#88): test points are kept nonnegative and ``xhat = |eta|``.
    sigma : float, array_like or callable
        Standard deviation of the curiosity (scalar or one value per coordinate), or a
        schedule ``sigma(n_evals)`` such as ``schedules.linear(2, 0.4, 80)`` (#96).
    zeta : float
        Momentum factor: curiosity mean is ``zeta * dxhat`` (paper: ``0 < zeta < 1``).
    lambda_ : float
        Forgetting factor in ``(0, 1]``; ``< 1`` lets the estimate track a moving optimum.
    rng : int, numpy.random.Generator or None
        Seed or generator for the curiosity.
    project : None, (lower, upper) or callable
        Projection of each test point onto a convex feasible set (see ``pybary.projections``).
    grad_window : int
        Number of recent test points used by ``gradient_estimate``.
    adapt_covariance : bool
        Draw the curiosity from the weighted covariance of the test points (#90):
        ``Sigma = cov_scale**2 * C + sigma_min**2 I`` once ``dim + 1`` points were told.
        Real ``nu`` only.
    cov_scale, sigma_min : float
        Scale of the adapted covariance and isotropic floor (default ``sigma / 10``).
    cancel_tol : float
        Complex ``nu`` only: a test point is rejected when its weight cancels the
        cumulative weight to below ``cancel_tol`` of their magnitudes (``n_rejected``).
    """

    def __init__(
        self,
        x0,
        nu: NuLike = 3.0,
        sigma=0.5,
        zeta: float = 0.0,
        lambda_: float = 1.0,
        rng=None,
        project: ProjectionLike = None,
        grad_window: int = 100,
        adapt_covariance: bool = False,
        cov_scale: float = 2.0,
        sigma_min: float | None = None,
        cancel_tol: float = 1e-6,
    ):
        self.nu = nu
        probe_nu = complex(nu(0)) if callable(nu) else complex(nu)
        self.is_complex = probe_nu.imag != 0
        if not probe_nu.real > 0:
            raise ValueError("nu must be positive (positive real part if complex).")
        if self.is_complex and adapt_covariance:
            raise ValueError("adapt_covariance is only available for real nu.")

        self.sigma_spec = sigma
        self.sigma = self._sigma_value(sigma(0) if callable(sigma) else sigma)
        self.zeta = float(zeta)
        self.lambda_ = float(lambda_)
        self._log_lambda = _log_lambda(lambda_)
        self.rng = np.random.default_rng(rng)
        project = make_projection(project)
        self.project = _nonnegative(project) if self.is_complex else project

        self.x0 = self.project(np.asarray(x0, dtype=float).ravel())
        self.dim = self.x0.size
        self.xhat = self.x0.copy()
        self.log_m = -np.inf
        self.step = np.zeros(self.dim)
        self.n_evals = 0
        self.n_tells = 0
        self.n_rejected = 0
        self.x_best: np.ndarray | None = None
        self.f_best = np.inf

        # complex state: m = _mt * exp(_scale), with |_mt| == 1 after each update
        self.eta = self.x0.astype(complex)
        self._scale = -np.inf
        self._mt = 0j
        self.cancel_tol = float(cancel_tol)

        # covariance adaptation
        self.adapt_covariance = bool(adapt_covariance)
        self.cov_scale = float(cov_scale)
        self.sigma_min = float(np.max(self.sigma)) / 10 if sigma_min is None else float(sigma_min)
        self.C = np.zeros((self.dim, self.dim))

        self._x0_pending = True
        self._center = self.xhat.copy()
        self._mean = np.zeros(self.dim)
        self._ask_cov: np.ndarray | None = None
        self._ask_sigma2 = self.sigma**2
        self._grad_s2: deque = deque(maxlen=grad_window)
        self._grad_log_w: deque = deque(maxlen=grad_window)
        self._grad_z: deque = deque(maxlen=grad_window)
        self._grad_nu: deque = deque(maxlen=grad_window)

    # ----------------------------------------------------------------- state
    @property
    def m(self) -> float:
        """Modulus of the cumulative weight (may overflow to ``inf``; see ``log_m``)."""
        with np.errstate(over="ignore"):
            return float(np.exp(self.log_m))

    def current_nu(self) -> float | complex:
        """Weight exponent for the next evaluation (evaluates the schedule, if any)."""
        raw = self.nu(self.n_evals) if callable(self.nu) else self.nu
        nu: float | complex = complex(raw) if self.is_complex else float(raw.real)
        if not nu.real > 0:
            raise ValueError("nu must be positive (positive real part if complex).")
        return nu

    @staticmethod
    def _sigma_value(value) -> np.ndarray:
        sigma = np.asarray(value, dtype=float)
        if np.any(sigma < 0) or not np.all(np.isfinite(sigma)):
            raise ValueError("sigma must be nonnegative and finite.")
        return sigma

    def current_sigma(self) -> np.ndarray:
        """Curiosity standard deviation for the next ``ask`` (evaluates the schedule)."""
        if callable(self.sigma_spec):
            return self._sigma_value(self.sigma_spec(self.n_evals))
        return self.sigma

    def curiosity_covariance(self) -> np.ndarray | None:
        """Covariance used by ``ask`` when adapting, else ``None`` (isotropic sigma)."""
        if not self.adapt_covariance or self.n_evals < self.dim + 1:
            return None
        return self.cov_scale**2 * self.C + self.sigma_min**2 * np.eye(self.dim)

    # --------------------------------------------------------------- ask/tell
    def ask(self, k: int = 1) -> np.ndarray:
        """Return ``k`` test points, shape ``(k, dim)``.

        The very first call returns ``x0`` as its first point.
        """
        if k < 1:
            raise ValueError("k must be >= 1.")
        mean = self.zeta * self.step
        n_random = k - 1 if self._x0_pending else k
        self.sigma = self.current_sigma()
        cov = self.curiosity_covariance()
        if cov is None:
            z = self.rng.normal(mean, self.sigma, size=(n_random, self.dim))
        else:
            L = np.linalg.cholesky(cov)
            z = mean + self.rng.standard_normal((n_random, self.dim)) @ L.T
        xs = self.xhat + z
        if self._x0_pending:
            xs = np.vstack([self.x0[None, :], xs])
            self._x0_pending = False
        self._center = self.xhat.copy()
        self._mean = mean
        self._ask_cov = cov
        self._ask_sigma2 = self.sigma**2
        return np.array([self.project(x) for x in xs])

    def tell(self, xs, fs) -> None:
        """Update the barycenter with test points ``xs`` and objective values ``fs``.

        Any points may be told (not only those returned by ``ask``); the gradient
        estimate, however, assumes they came from the last ``ask``.
        """
        xs = np.asarray(xs, dtype=float).reshape(-1, self.dim)
        fs = [fs] if np.ndim(fs) == 0 else list(fs)
        if len(fs) != len(xs):
            raise ValueError("xs and fs must have the same number of points.")
        if self._x0_pending:  # told without asking: x0 was not used as a test point
            self._x0_pending = False

        before = self.xhat.copy()
        for x, f in zip(xs, fs):
            f = _scalar(f)
            nu = self.current_nu()
            self.n_evals += 1
            if f < self.f_best:
                self.f_best, self.x_best = f, x.copy()
            if np.isnan(f) or f == np.inf:
                continue  # zero weight
            if isinstance(nu, complex):
                self._update_complex(x, -nu * f)
            else:
                self._update_real(x, -nu * f, nu)
        self.step = self.xhat - before
        self.n_tells += 1

    def _update_real(self, x: np.ndarray, log_w: float, nu: float) -> None:
        self.log_m = np.logaddexp(self._log_lambda + self.log_m, log_w)
        r = np.exp(log_w - self.log_m)  # w / m_n in [0, 1]
        d = x - self.xhat
        if self.adapt_covariance:  # weighted covariance, West's recursion
            self.C = (1 - r) * (self.C + r * np.outer(d, d))
        self.xhat = self.xhat + r * d
        self._grad_log_w.append(log_w)
        self._grad_z.append(x - self._center - self._mean)
        self._grad_nu.append(nu)
        self._grad_s2.append(self._ask_sigma2 if self._ask_cov is None else None)

    def _update_complex(self, x: np.ndarray, log_w: complex) -> None:
        old = self._scale + self._log_lambda if self._mt != 0 else -np.inf
        new_scale = max(old, log_w.real)
        a = self._mt * np.exp(old - new_scale) if self._mt != 0 else 0j
        b = np.exp(log_w - new_scale)
        mt = a + b
        if abs(mt) <= self.cancel_tol * (abs(a) + abs(b)):
            self.n_rejected += 1
            return
        self.eta = (a * self.eta + b * x) / mt
        self._scale = new_scale + np.log(abs(mt))
        self._mt = mt / abs(mt)
        self.log_m = self._scale
        self.xhat = np.abs(self.eta)

    # ----------------------------------------------------------------- extras
    def gradient_estimate(self) -> np.ndarray | None:
        """Smoothed gradient estimate from recent test points (#89).

        By Stein's lemma, for ``z ~ N(mu, Sigma)``,
        ``E[w (z - mu)] = -nu * Sigma @ E[w * grad f]``, so the self-normalized weighted
        mean of the centered curiosities gives ``g = -Sigma^{-1} sum_i p_i (z_i - mu_i) / nu``
        with ``p = softmax(log w)``. This is the paper's Theorem 1 read backwards. It is a
        diagnostic: the center moves inside the window, and the estimate is weighted toward
        low ``f``. Returns ``None`` until at least two points were told, for complex ``nu``,
        or when ``sigma`` is zero.
        """
        if self.is_complex or len(self._grad_z) < 2:
            return None
        log_w = np.array(self._grad_log_w)
        p = np.exp(log_w - log_w.max())
        p /= p.sum()
        z = np.array(self._grad_z)
        nu = np.array(self._grad_nu)
        if self._ask_cov is not None:
            return -np.linalg.solve(self._ask_cov, p @ z) / float(np.mean(nu))
        s2 = [np.broadcast_to(v, (self.dim,)) for v in self._grad_s2 if v is not None]
        if len(s2) != len(z) or np.any(np.array(s2) == 0):
            return None
        # per-point Stein scaling, so the estimate stays valid under a sigma schedule
        return -(p @ (z / (nu[:, None] * np.array(s2))))

    def merge(self, other: Barycenter) -> Barycenter:
        """Combine two partial barycenters (#84).

        ``(m_a, x_a) + (m_b, x_b) = (m_a + m_b, (m_a x_a + m_b x_b) / (m_a + m_b))``.
        Associative and commutative, so independent searches can be reduced in any order.
        For complex ``nu`` the complex barycenters are merged and the modulus is taken
        afterwards, as in the paper. Returns a new optimizer that keeps this one's settings.
        """
        if other.dim != self.dim:
            raise ValueError("Cannot merge barycenters of different dimensions.")
        if other.is_complex != self.is_complex:
            raise ValueError("Cannot merge real-nu and complex-nu barycenters.")
        out = copy.deepcopy(self)
        if self.is_complex:
            self._merge_complex_into(out, other)
        else:
            log_m = np.logaddexp(self.log_m, other.log_m)
            if np.isfinite(log_m):
                a = np.exp(self.log_m - log_m)
                b = np.exp(other.log_m - log_m)
                out.xhat = a * self.xhat + b * other.xhat
                if self.adapt_covariance:
                    d = self.xhat - other.xhat
                    out.C = a * self.C + b * other.C + a * b * np.outer(d, d)
            out.log_m = log_m
        out.n_evals = self.n_evals + other.n_evals
        out.n_tells = self.n_tells + other.n_tells
        out.n_rejected = self.n_rejected + other.n_rejected
        if other.f_best < self.f_best:
            out.f_best = other.f_best
            out.x_best = None if other.x_best is None else other.x_best.copy()
        out.step = np.zeros(self.dim)
        out._x0_pending = False
        return out

    def _merge_complex_into(self, out: Barycenter, other: Barycenter) -> None:
        parts = [p for p in (self, other) if p._mt != 0]
        if not parts:
            return
        scale = max(p._scale for p in parts)
        weights = [p._mt * np.exp(p._scale - scale) for p in parts]
        mt = sum(weights)
        if abs(mt) <= self.cancel_tol * sum(abs(w) for w in weights):
            raise ValueError("Complex weights cancel out; cannot merge these barycenters.")
        out.eta = sum(w * p.eta for w, p in zip(weights, parts)) / mt
        out._scale = scale + np.log(abs(mt))
        out._mt = mt / abs(mt)
        out.log_m = out._scale
        out.xhat = np.abs(out.eta)

    @staticmethod
    def merge_all(parts: Iterable[Barycenter]) -> Barycenter:
        """Merge any number of partial barycenters (left fold of :meth:`merge`)."""
        return reduce(Barycenter.merge, parts)


@dataclass
class BaryResult:
    """Outcome of :func:`minimize`."""

    x: np.ndarray
    """Barycenter estimate."""
    x_best: np.ndarray | None
    """Best evaluated test point."""
    f_best: float
    """Objective value at ``x_best`` (as measured, i.e. possibly noisy)."""
    n_evals: int
    """Number of oracle calls (including repeats)."""
    nit: int
    """Number of ask/tell iterations."""
    log_m: float
    reason: str
    """Why the run stopped: ``iterations``, ``max_evals``, ``xtol``, ``patience`` or
    ``callback``."""
    optimizer: Barycenter


def minimize(
    oracle: Callable,
    x0,
    *,
    iterations: int = 1000,
    batch_size: int = 1,
    max_evals: int | None = None,
    xtol: float | None = None,
    window: int = 50,
    patience: int | None = None,
    ftol: float = 0.0,
    repeats: int = 1,
    callback: Callable[[Barycenter], bool] | None = None,
    **kwargs,
) -> BaryResult:
    """Minimize ``oracle`` with the barycenter method.

    Stopping criteria (#83), any of which ends the run:

    - ``iterations``: number of ask/tell rounds;
    - ``max_evals``: budget of oracle calls (counting ``repeats``);
    - ``xtol``: ``||xhat_t - xhat_{t-window}|| < xtol``;
    - ``patience``: ``f_best`` did not improve by more than ``ftol`` for that many rounds;
    - ``callback(optimizer)`` returned ``True``.

    ``repeats > 1`` averages that many oracle calls per test point (#85).
    Remaining keyword arguments go to :class:`Barycenter`.
    """
    opt = Barycenter(x0, **kwargs)
    evaluate = averaged(oracle, repeats)
    history: deque = deque([opt.xhat.copy()], maxlen=window + 1)
    n_calls = 0
    best_seen, last_improvement = np.inf, 0
    reason = "iterations"
    nit = 0

    for nit in range(1, iterations + 1):
        k = batch_size
        if max_evals is not None:
            k = min(k, (max_evals - n_calls) // repeats)
            if k < 1:
                reason, nit = "max_evals", nit - 1
                break
        xs = opt.ask(k)
        opt.tell(xs, [evaluate(x) for x in xs])
        n_calls += k * repeats

        history.append(opt.xhat.copy())
        if opt.f_best < best_seen - ftol:
            best_seen, last_improvement = opt.f_best, nit

        if callback is not None and callback(opt):
            reason = "callback"
            break
        if xtol is not None and len(history) == history.maxlen:
            if np.linalg.norm(history[-1] - history[0]) < xtol:
                reason = "xtol"
                break
        if patience is not None and nit - last_improvement >= patience:
            reason = "patience"
            break
        if max_evals is not None and n_calls >= max_evals:
            reason = "max_evals"
            break

    return BaryResult(
        x=opt.xhat.copy(),
        x_best=None if opt.x_best is None else opt.x_best.copy(),
        f_best=opt.f_best,
        n_evals=n_calls,
        nit=nit,
        log_m=float(opt.log_m),
        reason=reason,
        optimizer=opt,
    )
