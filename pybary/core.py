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

import builtins
import copy
from collections import deque
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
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
        Complex ``nu`` only: a test point is rejected (counted in ``n_rejected``) when adding
        its weight to the cumulative weight leaves less than ``cancel_tol`` of their summed
        magnitudes. Near-cancellations make ``eta = sum w x / sum w`` blow up and throw the
        estimate far away; the default 0.5 removed those failures in tests (#106).
    normalize : bool
        Scale-invariant weights (#109): use ``exp(-nu * (f - f0) / s)``, where ``f0`` is the
        first objective value and ``s`` the standard deviation of the first ``norm_window``
        values (then frozen, so all weights stay on one scale). The search is exactly
        invariant to ``f -> a * f + b`` (``a > 0``) and ``nu`` becomes dimensionless; values
        around 30 worked well across the benchmark functions.
    norm_window : int
        Number of initial evaluations used to estimate ``s``.
    adapt_sigma : bool
        Automatic curiosity scale (#110): a success rule multiplies ``sigma`` up when a test
        point beats the barycenter's weighted mean value ``fbar`` and down otherwise, targeting
        a success rate ``success_target``. ``sigma`` is the initial value. Real ``nu`` only.
    success_target : float
        Target success rate of ``adapt_sigma`` (1/5 rule by default).
    complex_estimator : {"modulus", "real"}
        Complex ``nu`` only (#119). ``"modulus"`` (the paper's ``xhat = |eta|``) keeps test
        points nonnegative. ``"real"`` uses ``xhat = Re(eta)``, which is translation-equivariant
        and works on any domain without shifting the variables.
    adapt_phase : bool
        Complex ``nu`` only (#118). Reinterpret ``Im(nu)`` as a dimensionless target phase
        spread ``c`` and use ``q = c / sd_w(f)`` at each evaluation, where ``sd_w(f)`` is the
        standard deviation of the objective values weighted by ``|w|`` (the spread among the
        points that carry weight, so outliers do not shrink ``q``). This keeps the phase
        coherence of the weights from collapsing in high dimension (see the complex-nu analysis
        page); ``c`` around 1 is a good start.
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
        cancel_tol: float = 0.5,
        normalize: bool = False,
        norm_window: int = 50,
        adapt_sigma: bool = False,
        success_target: float = 0.2,
        complex_estimator: str = "modulus",
        adapt_phase: bool = False,
    ):
        self.nu = nu
        probe_nu = complex(nu(0)) if callable(nu) else complex(nu)
        self.is_complex = probe_nu.imag != 0
        if not probe_nu.real > 0:
            raise ValueError("nu must be positive (positive real part if complex).")
        if self.is_complex and adapt_covariance:
            raise ValueError("adapt_covariance is only available for real nu.")
        if self.is_complex and adapt_sigma:
            raise ValueError("adapt_sigma is only available for real nu.")
        if adapt_sigma and callable(sigma):
            raise ValueError("adapt_sigma needs an initial sigma value, not a schedule.")
        if not 0 < success_target < 1:
            raise ValueError("success_target must be in (0, 1).")
        if norm_window < 2:
            raise ValueError("norm_window must be >= 2.")
        if complex_estimator not in ("modulus", "real"):
            raise ValueError("complex_estimator must be 'modulus' or 'real'.")
        if adapt_phase and not self.is_complex:
            raise ValueError("adapt_phase needs a complex nu (its imaginary part is the target).")
        self.complex_estimator = complex_estimator

        self.sigma_spec = sigma
        self.sigma = self._sigma_value(sigma(0) if callable(sigma) else sigma)
        self.zeta = float(zeta)
        self.lambda_ = float(lambda_)
        self._log_lambda = _log_lambda(lambda_)
        self.rng = np.random.default_rng(rng)
        project = make_projection(project)
        needs_sign = self.is_complex and complex_estimator == "modulus"
        self.project = _nonnegative(project) if needs_sign else project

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

        # effective sample size (#108): log sum |w| and log sum |w|^2, with forgetting
        self._log_s1 = -np.inf
        self._log_s2 = -np.inf

        # scale-invariant weights (#109): running mean/variance of f
        self.normalize = bool(normalize)
        self.norm_window = int(norm_window)
        self._f_count = 0
        self._f_mean = 0.0
        self._f_var = 0.0
        self._f_anchor = np.nan

        # adaptive phase (#118): |w|-weighted mean/variance of the objective values
        self.adapt_phase = bool(adapt_phase)
        self._phase_mean = np.nan
        self._phase_var = 0.0

        # automatic sigma (#110)
        self.adapt_sigma = bool(adapt_sigma)
        self.success_target = float(success_target)
        self.sigma_factor = 1.0
        self.fbar = np.nan
        self.n_success = 0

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

    @property
    def ess(self) -> float:
        """Kish's effective sample size ``(sum w)^2 / sum w^2`` of the (forgotten) weights.

        Equals the number of points for equal weights and 1 when a single point dominates
        (#108). For complex ``nu`` the moduli ``|w|`` are used.
        """
        if self._log_s2 == -np.inf:
            return 0.0
        return float(np.exp(2 * self._log_s1 - self._log_s2))

    @property
    def objective_scale(self) -> float:
        """Scale ``s`` of the objective used by ``normalize``.

        Standard deviation of the first ``norm_window`` objective values, then frozen.
        """
        return float(np.sqrt(self._f_var)) if self._f_var > 0 else 1.0

    def _record_f(self, f: float) -> None:
        if np.isnan(self._f_anchor):
            self._f_anchor = f
        if self._f_count >= self.norm_window:
            return  # scale frozen after warm-up: weights stay consistent over the run
        self._f_count += 1
        a = 1.0 / self._f_count
        delta = f - self._f_mean
        self._f_mean += a * delta
        self._f_var = (1 - a) * (self._f_var + a * delta * delta)

    @property
    def phase_scale(self) -> float:
        """``|w|``-weighted standard deviation of the objective values (``adapt_phase``)."""
        return float(np.sqrt(self._phase_var))

    def _record_phase(self, f: float, log_abs_w: float) -> None:
        """West's weighted variance with the fraction ``|w| / sum |w|`` (after the update)."""
        if np.isnan(self._phase_mean):
            self._phase_mean = f
            return
        r = float(np.exp(log_abs_w - self._log_s1))
        delta = f - self._phase_mean
        self._phase_mean += r * delta
        self._phase_var = (1 - r) * (self._phase_var + r * delta * delta)

    def _phase_adapted(self, nu: complex, target: float) -> complex:
        """Replace ``Im(nu)`` by ``target / sd(f)`` (zero until the spread is known)."""
        spread = self.phase_scale
        q = target / spread if spread > 0 else 0.0
        return complex(nu.real, q)

    def _record_ess(self, log_abs_w: float) -> None:
        self._log_s1 = np.logaddexp(self._log_lambda + self._log_s1, log_abs_w)
        self._log_s2 = np.logaddexp(2 * self._log_lambda + self._log_s2, 2 * log_abs_w)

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
        if self.adapt_sigma:
            return self._sigma_value(self.sigma_spec) * self.sigma_factor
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
            if self.normalize:
                self._record_f(f)
                scale = self.objective_scale
                target = nu.imag if isinstance(nu, complex) else 0.0
                nu = nu / scale
                value = f - self._f_anchor
            else:
                target = nu.imag if isinstance(nu, complex) else 0.0
                value = f
            if self.adapt_phase and isinstance(nu, complex):
                nu = self._phase_adapted(nu, target)
            if self.adapt_sigma:
                self._adapt_sigma(f)
            if isinstance(nu, complex):
                accepted = self._update_complex(x, -nu * value)
                if accepted and self.adapt_phase:
                    self._record_phase(f, (-nu * value).real)
            else:
                self._update_real(x, -nu * value, nu, f)
        self.step = self.xhat - before
        self.n_tells += 1

    def _adapt_sigma(self, f: float) -> None:
        """1/5-style success rule against the weighted mean value ``fbar`` (#110)."""
        if np.isnan(self.fbar):
            return
        success = f < self.fbar
        self.n_success += int(success)
        damping = 1.0 + self.dim / 2.0
        p = self.success_target
        self.sigma_factor *= float(np.exp((float(success) - p) / (damping * (1.0 - p))))

    def _update_real(self, x: np.ndarray, log_w: float, nu: float, f: float = np.nan) -> None:
        self.log_m = np.logaddexp(self._log_lambda + self.log_m, log_w)
        r = np.exp(log_w - self.log_m)  # w / m_n in [0, 1]
        self._record_ess(log_w)
        if np.isnan(self.fbar):
            self.fbar = f
        else:
            self.fbar += r * (f - self.fbar)
        d = x - self.xhat
        if self.adapt_covariance:  # weighted covariance, West's recursion
            self.C = (1 - r) * (self.C + r * np.outer(d, d))
        self.xhat = self.xhat + r * d
        self._grad_log_w.append(log_w)
        self._grad_z.append(x - self._center - self._mean)
        self._grad_nu.append(nu)
        self._grad_s2.append(self._ask_sigma2 if self._ask_cov is None else None)

    def _update_complex(self, x: np.ndarray, log_w: complex) -> bool:
        old = self._scale + self._log_lambda if self._mt != 0 else -np.inf
        new_scale = max(old, log_w.real)
        a = self._mt * np.exp(old - new_scale) if self._mt != 0 else 0j
        b = np.exp(log_w - new_scale)
        mt = a + b
        if abs(mt) <= self.cancel_tol * (abs(a) + abs(b)):
            self.n_rejected += 1
            return False
        self._record_ess(log_w.real)
        self.eta = (a * self.eta + b * x) / mt
        self._scale = new_scale + np.log(abs(mt))
        self._mt = mt / abs(mt)
        self.log_m = self._scale
        self.xhat = self._complex_estimate(self.eta)
        return True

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
        if self.is_complex and other.complex_estimator != self.complex_estimator:
            raise ValueError("Cannot merge barycenters with different complex estimators.")
        out = copy.deepcopy(self)
        shift_self, shift_other = self._merge_shifts(other)
        if self.is_complex:
            self._merge_complex_into(out, other)
        else:
            log_ma, log_mb = self.log_m + shift_self, other.log_m + shift_other
            log_m = np.logaddexp(log_ma, log_mb)
            if np.isfinite(log_m):
                a = np.exp(log_ma - log_m)
                b = np.exp(log_mb - log_m)
                out.xhat = a * self.xhat + b * other.xhat
                if self.adapt_covariance:
                    d = self.xhat - other.xhat
                    out.C = a * self.C + b * other.C + a * b * np.outer(d, d)
                if not np.isnan(self.fbar) and not np.isnan(other.fbar):
                    out.fbar = a * self.fbar + b * other.fbar
            out.log_m = log_m
        out._log_s1 = np.logaddexp(self._log_s1 + shift_self, other._log_s1 + shift_other)
        out._log_s2 = np.logaddexp(self._log_s2 + 2 * shift_self, other._log_s2 + 2 * shift_other)
        out.n_evals = self.n_evals + other.n_evals
        out.n_tells = self.n_tells + other.n_tells
        out.n_rejected = self.n_rejected + other.n_rejected
        if other.f_best < self.f_best:
            out.f_best = other.f_best
            out.x_best = None if other.x_best is None else other.x_best.copy()
        out.step = np.zeros(self.dim)
        out._x0_pending = False
        return out

    def _complex_estimate(self, eta: np.ndarray) -> np.ndarray:
        """``|eta|`` (paper) or ``Re(eta)`` according to ``complex_estimator`` (#119)."""
        if self.complex_estimator == "real":
            return eta.real.copy()
        return np.abs(eta)

    def _merge_shifts(self, other: Barycenter) -> tuple[float, float]:
        """Log-weight offsets that put two normalized searches on a common reference.

        With ``normalize`` each search measures ``f`` from its own first value ``f0`` in units
        of its own ``objective_scale``. Re-anchoring both at the lower ``f0`` makes equal
        objective values weigh the same (exactly when the scales agree). Without ``normalize``
        the offsets are zero.
        """
        if not (self.normalize and other.normalize) or callable(self.nu):
            return 0.0, 0.0
        anchors = [p._f_anchor for p in (self, other)]
        if any(np.isnan(a) for a in anchors):
            return 0.0, 0.0
        ref = min(anchors)
        nu = float(np.real(self.nu))
        return tuple(  # type: ignore[return-value]
            -nu * (a - ref) / p.objective_scale for a, p in zip(anchors, (self, other))
        )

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
        out.xhat = self._complex_estimate(out.eta)

    @staticmethod
    def merge_all(parts: Iterable[Barycenter]) -> Barycenter:
        """Merge any number of partial barycenters (left fold of :meth:`merge`)."""
        return reduce(Barycenter.merge, parts)


@dataclass
class BaryResult:
    """Outcome of :func:`minimize`."""

    x: np.ndarray
    """Barycenter estimate (of the run that found ``x_best`` when restarting)."""
    x_best: np.ndarray | None
    """Best evaluated test point."""
    f_best: float
    """Objective value at ``x_best`` (as measured, i.e. possibly noisy)."""
    n_evals: int
    """Number of oracle calls (including repeats), over all runs."""
    nit: int
    """Number of ask/tell iterations, over all runs."""
    log_m: float
    reason: str
    """Why the (last) run stopped: ``iterations``, ``max_evals``, ``xtol``, ``patience``,
    ``min_ess`` or ``callback``."""
    optimizer: Barycenter
    """Optimizer of the run that found ``x_best``."""
    runs: list[RunSummary] = field(default_factory=list)
    """One entry per run (a single entry without restarts)."""


@dataclass
class RunSummary:
    """Summary of one run inside :func:`minimize` (several when restarting)."""

    x: np.ndarray
    f_best: float
    n_evals: int
    nit: int
    reason: str
    sigma_scale: float
    """Multiplier applied to the initial ``sigma`` for this run."""


RESTART_REASONS = ("xtol", "patience", "min_ess")


def _run(
    opt: Barycenter,
    evaluate: Callable,
    *,
    iterations: int,
    batch_size: int,
    max_calls: int | None,
    repeats: int,
    xtol: float | None,
    window: int,
    patience: int | None,
    ftol: float,
    min_ess: float | None,
    callback: Callable[[Barycenter], bool] | None,
    map_fn: Callable = map,
) -> tuple[str, int, int]:
    """One search until a stopping criterion; returns ``(reason, n_calls, nit)``."""
    history: deque = deque([opt.xhat.copy()], maxlen=window + 1)
    n_calls = 0
    best_seen, last_improvement = np.inf, 0
    reason = "iterations"
    nit = 0
    for nit in range(1, iterations + 1):
        k = batch_size
        if max_calls is not None:
            k = min(k, (max_calls - n_calls) // repeats)
            if k < 1:
                return "max_evals", n_calls, nit - 1
        xs = opt.ask(k)
        opt.tell(xs, list(map_fn(evaluate, xs)))
        n_calls += k * repeats

        history.append(opt.xhat.copy())
        if opt.f_best < best_seen - ftol:
            best_seen, last_improvement = opt.f_best, nit

        if callback is not None and callback(opt):
            return "callback", n_calls, nit
        if xtol is not None and len(history) == history.maxlen:
            if np.linalg.norm(history[-1] - history[0]) < xtol:
                return "xtol", n_calls, nit
        if patience is not None and nit - last_improvement >= patience:
            return "patience", n_calls, nit
        if min_ess is not None and opt.n_evals >= window and opt.ess < min_ess:
            return "min_ess", n_calls, nit
        if max_calls is not None and n_calls >= max_calls:
            return "max_evals", n_calls, nit
    return reason, n_calls, nit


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
    min_ess: float | None = None,
    repeats: int = 1,
    callback: Callable[[Barycenter], bool] | None = None,
    restarts: int = 0,
    restart_sigma_factor: float = 1.0,
    restart_sigma_max: float = 4.0,
    restart_from: str = "best",
    map: Callable | None = None,
    **kwargs,
) -> BaryResult:
    """Minimize ``oracle`` with the barycenter method.

    Stopping criteria (#83), any of which ends a run:

    - ``iterations``: number of ask/tell rounds (per run);
    - ``max_evals``: budget of oracle calls (counting ``repeats``), over all runs;
    - ``xtol``: ``||xhat_t - xhat_{t-window}|| < xtol``;
    - ``patience``: ``f_best`` did not improve by more than ``ftol`` for that many rounds;
    - ``min_ess``: the effective sample size of the weights fell below this value (#108);
    - ``callback(optimizer)`` returned ``True``.

    ``repeats > 1`` averages that many oracle calls per test point (#85).

    Restarts (#111): with ``restarts=k``, a run that stops by stagnation (``xtol``,
    ``patience`` or ``min_ess``) is followed by a fresh run, until ``k`` restarts or the
    budget are used. ``sigma`` is multiplied by ``restart_sigma_factor`` at each restart
    (capped at ``restart_sigma_max`` times the initial value). ``restart_from="best"`` restarts
    at the best point found, which resets the accumulated weights (helps on curved valleys
    such as Rosenbrock); ``restart_from="perturbed"`` adds noise of the new curiosity scale to
    leave the current basin (helps on multimodal functions such as Ackley, best with
    ``restart_sigma_factor=2``). Runs are not merged (they may sit in different basins); the
    result comes from the run that found the best point. If no stagnation criterion is
    given, ``patience = 30 * dim`` (at least 100) is used.

    ``map`` evaluates the points of each ``ask(batch_size)`` (#113): pass
    ``ProcessPoolExecutor().map``, a Dask/Ray map, or any function with the signature of the
    built-in ``map``, so expensive oracles run in parallel. The oracle must then be picklable
    (a module-level function, not a lambda).

    Remaining keyword arguments go to :class:`Barycenter`.
    """
    map_fn: Callable = builtins.map if map is None else map
    if restarts < 0:
        raise ValueError("restarts must be >= 0.")
    if restart_from not in ("best", "perturbed"):
        raise ValueError("restart_from must be 'best' or 'perturbed'.")
    evaluate = averaged(oracle, repeats)
    opt = Barycenter(x0, **kwargs)
    if restarts and xtol is None and patience is None and min_ess is None:
        patience = max(100, 30 * opt.dim)

    runs: list[RunSummary] = []
    best_opt = opt
    total_calls = total_nit = 0
    sigma_scale = 1.0
    while True:
        remaining = None if max_evals is None else max_evals - total_calls
        reason, calls, nit = _run(
            opt,
            evaluate,
            iterations=iterations,
            batch_size=batch_size,
            max_calls=remaining,
            repeats=repeats,
            xtol=xtol,
            window=window,
            patience=patience,
            ftol=ftol,
            min_ess=min_ess,
            callback=callback,
            map_fn=map_fn,
        )
        total_calls += calls
        total_nit += nit
        runs.append(RunSummary(opt.xhat.copy(), opt.f_best, calls, nit, reason, sigma_scale))
        if opt.f_best < best_opt.f_best or opt is best_opt:
            best_opt = opt
        out_of_budget = max_evals is not None and total_calls + repeats > max_evals
        if len(runs) > restarts or reason not in RESTART_REASONS or out_of_budget:
            break
        sigma_scale = min(sigma_scale * restart_sigma_factor, restart_sigma_max)
        opt = _restart(opt, best_opt, kwargs, sigma_scale, restart_from)

    return BaryResult(
        x=best_opt.xhat.copy(),
        x_best=None if best_opt.x_best is None else best_opt.x_best.copy(),
        f_best=best_opt.f_best,
        n_evals=total_calls,
        nit=total_nit,
        log_m=float(best_opt.log_m),
        reason=reason,
        optimizer=best_opt,
        runs=runs,
    )


def _restart(
    last: Barycenter, best: Barycenter, kwargs: dict, sigma_scale: float, restart_from: str
) -> Barycenter:
    """New run with a larger curiosity and a fresh seed.

    ``restart_from="best"`` starts at the best point found; ``"perturbed"`` starts at that
    point plus Gaussian noise with the new run's curiosity scale, to leave the current basin.
    """
    sigma = kwargs.get("sigma", 0.5)
    if callable(sigma):
        base = sigma
        new_sigma: object = lambda n: sigma_scale * np.asarray(base(n))  # noqa: E731
    else:
        new_sigma = sigma_scale * np.asarray(sigma, dtype=float)
    seed = int(last.rng.integers(2**63 - 1))
    start = best.x_best if best.x_best is not None else best.xhat
    if restart_from == "perturbed":
        scale = new_sigma(0) if callable(new_sigma) else new_sigma
        start = start + last.rng.normal(0.0, 1.0, size=start.shape) * np.asarray(scale)
    return Barycenter(start, **{**kwargs, "sigma": new_sigma, "rng": seed})
