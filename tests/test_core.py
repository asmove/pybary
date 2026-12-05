from __future__ import annotations

import numpy as np
import pytest
from numpy.testing import assert_allclose

from pybary import (
    Barycenter,
    PartialOracle,
    averaged,
    bary_batch,
    bary_recursive,
    minimize,
    projections,
    schedules,
)


def quad(x):
    return float(np.sum((np.asarray(x) - np.array([1.0, -2.0])) ** 2))


def asymmetric(x):
    # minimizer at 0; much steeper on the left than on the right
    x = float(np.asarray(x).ravel()[0])
    return 10 * x**2 if x < 0 else 0.1 * x**2


def reference_recursive(oracle, x0, nu, sigma, zeta, lambda_, iterations, seed):
    """Phase-1 loop, kept as a reference for backwards compatibility."""
    rng = np.random.default_rng(seed)
    xhat = np.asarray(x0, dtype=float).ravel()
    log_m = -nu * oracle(xhat)
    step = np.zeros_like(xhat)
    for _ in range(iterations):
        z = rng.normal(zeta * step, sigma, size=xhat.shape)
        log_w = -nu * oracle(xhat + z)
        log_m = np.logaddexp(np.log(lambda_) + log_m, log_w)
        step = z * np.exp(log_w - log_m)
        xhat = xhat + step
    return xhat


# ------------------------------------------------------------------ #79 ask/tell
def test_wrapper_matches_reference_loop():
    args = dict(nu=3, sigma=0.5, zeta=0.3, lambda_=0.99, iterations=300)
    _, xhat = bary_recursive(quad, [0, 0], rng=7, **args)
    expected = reference_recursive(quad, [0, 0], seed=7, **args)
    assert_allclose(xhat, expected, rtol=1e-10, atol=1e-12)


def test_batch_matches_logsumexp():
    rng = np.random.default_rng(0)
    xs = rng.normal(size=(50, 2))
    f = np.array([quad(x) for x in xs])
    log_w = -2 * f + np.arange(49, -1, -1) * np.log(0.9)
    w = np.exp(log_w - log_w.max())
    assert_allclose(bary_batch(quad, xs, nu=2, lambda_=0.9), w @ xs / w.sum())


def test_first_ask_returns_x0_then_random_points():
    opt = Barycenter([3.0, 4.0], rng=0)
    xs = opt.ask(4)
    assert xs.shape == (4, 2)
    assert_allclose(xs[0], [3, 4])
    assert not np.allclose(xs[1], [3, 4])
    assert opt.ask(2).shape == (2, 2)


def test_tell_arbitrary_points_and_validation():
    opt = Barycenter([0.0, 0.0])
    opt.tell([[1.0, 1.0], [3.0, 3.0]], [0.0, 0.0])
    assert_allclose(opt.xhat, [2, 2])
    assert opt.n_evals == 2
    with pytest.raises(ValueError, match="same number"):
        opt.tell([[1.0, 1.0]], [0.0, 1.0])
    with pytest.raises(ValueError, match="scalar"):
        opt.tell([[1.0, 1.0]], [[1.0, 2.0]])


def test_vectorized_ask_tell_converges():
    opt = Barycenter([0, 0], sigma=0.3, rng=1)
    for _ in range(300):
        xs = opt.ask(8)
        opt.tell(xs, [quad(x) for x in xs])
    assert_allclose(opt.xhat, [1, -2], atol=0.1)


def test_infinite_and_nan_values_get_zero_weight():
    opt = Barycenter([0.0])
    opt.tell([[0.0], [5.0], [7.0]], [0.0, np.inf, np.nan])
    assert_allclose(opt.xhat, [0.0])
    assert opt.n_evals == 3


@pytest.mark.parametrize("nu", [0, -1])
def test_nu_must_be_positive(nu):
    with pytest.raises(ValueError, match="nu"):
        Barycenter([0.0], nu=nu)


# ------------------------------------------------------------------ #80 best point
def test_best_point_tracking():
    res = minimize(asymmetric, [2.0], iterations=300, nu=1, sigma=0.5, rng=0)
    assert res.f_best == pytest.approx(asymmetric(res.x_best))
    assert res.f_best <= asymmetric(res.x)


def test_best_value_is_non_increasing():
    opt = Barycenter([2.0], rng=0)
    seen = []
    for _ in range(100):
        xs = opt.ask(1)
        opt.tell(xs, [asymmetric(xs[0])])
        seen.append(opt.f_best)
    assert np.all(np.diff(seen) <= 0)


# ------------------------------------------------------------------ #81 nu schedules
def test_schedules():
    lin = schedules.linear(1, 5, 4)
    assert [lin(n) for n in (0, 2, 4, 10)] == [1, 3, 5, 5]
    geo = schedules.geometric(1, 2, max_value=5)
    assert [geo(n) for n in (0, 1, 2, 3)] == [1, 2, 4, 5]
    assert schedules.constant(3)(100) == 3
    with pytest.raises(ValueError):
        schedules.linear(1, 2, 0)
    with pytest.raises(ValueError):
        schedules.geometric(0, 2)


def test_increasing_nu_reduces_bias():
    def error(nu):
        errs = []
        for seed in range(10):
            res = minimize(asymmetric, [2.0], iterations=2000, nu=nu, sigma=0.5, rng=seed)
            errs.append(abs(res.x[0]))
        return np.mean(errs)

    assert error(schedules.geometric(1, 1.005, max_value=200)) < error(1.0)


def test_schedule_receives_evaluation_count():
    calls = []

    def nu(n):
        calls.append(n)
        return 1.0

    minimize(quad, [0, 0], iterations=5, nu=nu, rng=0)
    # one extra call at construction detects real vs complex nu
    assert calls[-5:] == [0, 1, 2, 3, 4]


# ------------------------------------------------------------------ #82 projection
def test_box_projection_keeps_estimate_feasible():
    opt = Barycenter([0.5, 0.5], sigma=2.0, project=(0.0, 1.0), rng=0)
    for _ in range(500):
        xs = opt.ask(1)
        assert np.all((xs >= 0) & (xs <= 1))
        opt.tell(xs, [quad(xs[0])])
        assert np.all((opt.xhat >= 0) & (opt.xhat <= 1))
    # constrained minimizer of quad on the unit box is (1, 0)
    assert_allclose(opt.xhat, [1, 0], atol=0.1)


def test_ball_and_callable_projection():
    proj = projections.ball([0, 0], 1.0)
    assert_allclose(proj(np.array([3.0, 4.0])), [0.6, 0.8])
    assert_allclose(proj(np.array([0.1, 0.1])), [0.1, 0.1])
    res = minimize(quad, [0, 0], iterations=500, project=proj, rng=0)
    assert np.linalg.norm(res.x) <= 1 + 1e-12


def test_projection_validation():
    with pytest.raises(TypeError):
        Barycenter([0.0], project="box")
    with pytest.raises(ValueError):
        projections.box(1, 0)
    with pytest.raises(ValueError):
        projections.ball([0], -1)
    assert_allclose(projections.nonnegative()(np.array([-1.0, 2.0])), [0, 2])


# ------------------------------------------------------------------ #83 stopping
def test_max_evals_is_respected():
    res = minimize(quad, [0, 0], iterations=10_000, batch_size=3, max_evals=10, rng=0)
    assert res.n_evals == 10  # 3 + 3 + 3 + 1 (last batch truncated)
    assert res.reason == "max_evals"
    res = minimize(quad, [0, 0], iterations=10_000, max_evals=12, repeats=4, rng=0)
    assert res.n_evals == 12
    assert res.optimizer.n_evals == 3


def test_xtol_patience_callback_and_iterations():
    res = minimize(quad, [0, 0], iterations=10_000, xtol=1e-3, window=20, rng=0)
    assert res.reason == "xtol" and res.nit < 10_000
    res = minimize(quad, [0, 0], iterations=10_000, patience=30, rng=0)
    assert res.reason == "patience" and res.nit < 10_000
    res = minimize(quad, [0, 0], iterations=100, callback=lambda o: o.n_evals >= 7)
    assert res.reason == "callback" and res.nit == 7
    res = minimize(quad, [0, 0], iterations=5, rng=0)
    assert res.reason == "iterations" and res.nit == 5 and res.n_evals == 5


# ------------------------------------------------------------------ #84 merge
def test_merge_equals_batch_of_union():
    rng = np.random.default_rng(3)
    a_pts, b_pts = rng.normal(size=(20, 2)), rng.normal(size=(30, 2))
    a, b = Barycenter(a_pts[0]), Barycenter(b_pts[0])
    a.tell(a_pts, [quad(x) for x in a_pts])
    b.tell(b_pts, [quad(x) for x in b_pts])
    merged = a.merge(b)
    assert_allclose(merged.xhat, bary_batch(quad, np.vstack([a_pts, b_pts]), nu=3))
    assert merged.n_evals == 50
    assert merged.f_best == min(a.f_best, b.f_best)


def test_merge_is_associative_and_commutative():
    parts = []
    for seed in range(3):
        opt = Barycenter([0, 0], rng=seed)
        for _ in range(50):
            xs = opt.ask(1)
            opt.tell(xs, [quad(xs[0])])
        parts.append(opt)
    a, b, c = parts
    left = a.merge(b).merge(c)
    right = a.merge(b.merge(c))
    swapped = c.merge(a).merge(b)
    assert_allclose(left.xhat, right.xhat)
    assert_allclose(left.xhat, swapped.xhat)
    assert_allclose(Barycenter.merge_all(parts).xhat, left.xhat)
    assert left.log_m == pytest.approx(right.log_m)


def test_merge_dimension_mismatch_and_empty():
    with pytest.raises(ValueError):
        Barycenter([0.0]).merge(Barycenter([0.0, 0.0]))
    empty = Barycenter([0.0]).merge(Barycenter([0.0]))
    assert empty.log_m == -np.inf


# ------------------------------------------------------------------ #85 noise
def test_averaged_oracle():
    calls = []

    def noisy(x):
        calls.append(1)
        return 1.0 + len(calls) % 2  # alternates 2, 1

    mean = averaged(noisy, 4)
    assert mean(0) == pytest.approx(1.5)
    assert len(calls) == 4
    assert averaged(noisy, 1) is noisy
    with pytest.raises(ValueError):
        averaged(noisy, 0)


def test_repeats_reduce_noise_error():
    def run(repeats):
        errs = []
        for seed in range(8):
            noise = np.random.default_rng(100 + seed)

            def noisy(x):
                return quad(x) + noise.normal(0, 2.0)

            res = minimize(noisy, [0, 0], max_evals=4000, repeats=repeats, nu=1, rng=seed)
            errs.append(np.linalg.norm(res.x - [1, -2]))
        return np.mean(errs)

    assert run(8) < run(1)


# ------------------------------------------------------------------ #86 partial
def test_partial_oracle_is_unbiased_and_cyclic():
    centers = np.array([[0.0], [2.0], [4.0]])

    def term(x, j):
        return float(np.sum((np.asarray(x) - centers[j]) ** 2))

    po = PartialOracle(term, 3, rng=0)
    x = np.array([1.0])
    assert np.mean([po(x) for _ in range(6000)]) == pytest.approx(po.full(x), rel=0.05)

    cyc = PartialOracle(term, 3, order="cyclic", scale=1)
    assert [cyc(x) for _ in range(3)] == [term(x, 0), term(x, 1), term(x, 2)]

    # moderately heterogeneous terms + forgetting factor: converges to the mean of centers.
    # (With very heterogeneous terms the lucky low-value draws dominate; see README.)
    mild = np.array([[1.5], [2.0], [2.5]])

    def mild_term(x, j):
        return float(np.sum((np.asarray(x) - mild[j]) ** 2))

    for seed in range(3):
        po = PartialOracle(mild_term, 3, rng=seed)
        res = minimize(po, [0.0], iterations=3000, nu=0.5, lambda_=0.99, rng=seed)
        assert abs(res.x[0] - 2.0) < 0.25

    with pytest.raises(ValueError):
        PartialOracle(term, 0)
    with pytest.raises(ValueError):
        PartialOracle(term, 3, order="shuffled")


# ------------------------------------------------------------------ #89 gradient
def test_gradient_estimate_on_linear_function():
    g = np.array([2.0, -1.0])
    opt = Barycenter([0.0, 0.0], nu=1.0, sigma=0.2, rng=0, grad_window=20_000)
    assert opt.gradient_estimate() is None
    xs = opt.ask(20_000)  # single ask: center is fixed, Stein's identity is exact
    opt.tell(xs, xs @ g)
    assert_allclose(opt.gradient_estimate(), g, atol=0.1)


def test_gradient_estimate_points_downhill_during_search():
    opt = Barycenter([3.0, 3.0], nu=1.0, sigma=0.3, rng=0)
    for _ in range(30):
        xs = opt.ask(1)
        opt.tell(xs, [quad(xs[0])])
    g = opt.gradient_estimate()
    true = 2 * (opt.xhat - np.array([1.0, -2.0]))
    assert g @ true > 0


# ------------------------------------------------------------------ #87 tracking
def test_forgetting_factor_tracks_moving_optimum():
    from examples.tracking import tracking_error

    assert tracking_error(0.9, steps=2000) < 0.5 * tracking_error(1.0, steps=2000)


# ------------------------------------------------------------------ #88 complex nu
def far_and_near_points():
    near = np.linspace(1.5, 2.5, 21)
    far = np.linspace(4.0, 6.0, 201)  # steep region: f'(x) in [4, 8]
    return np.r_[near, far][:, None]


def parabola(x):
    return float(np.sum((np.asarray(x) - 2.0) ** 2))


def test_complex_nu_discounts_high_gradient_measurements():
    # Theorem 3: away from critical points the phase rotates fast and contributions cancel
    xs = far_and_near_points()
    fs = [parabola(x) for x in xs]
    real, cplx = Barycenter([1.0], nu=0.1), Barycenter([1.0], nu=0.1 + 5j)
    real.tell(xs, fs)
    cplx.tell(xs, fs)
    assert abs(real.xhat[0] - 2) > 2  # pulled toward the far, steep points
    assert abs(cplx.xhat[0] - 2) < 0.25


def test_complex_batch_matches_definition():
    xs = far_and_near_points()
    nu = 0.3 + 2j
    w = np.exp(-nu * np.array([parabola(x) for x in xs]))
    eta = (w @ xs) / w.sum()
    opt = Barycenter([1.0], nu=nu)
    opt.tell(xs, [parabola(x) for x in xs])
    assert_allclose(opt.eta, eta)
    assert_allclose(opt.xhat, np.abs(eta))
    assert opt.log_m == pytest.approx(np.log(abs(w.sum())))


def test_complex_recursive_search_reduces_bias():
    # The complex recursion is numerically sensitive (rounding differences grow along the run),
    # so assert on robust statistics over many seeds rather than on a few lucky runs.
    def errors(nu):
        return np.array(
            [
                np.linalg.norm(minimize(parabola, [0.5, 0.5], iterations=2000, nu=nu, rng=s).x - 2)
                for s in range(20)
            ]
        )

    real, cplx = errors(1.0), errors(1 + 2j)
    assert np.median(cplx) < 0.5 * np.median(real)
    assert np.sum(cplx > 0.5) <= 2  # heavy tail: a few runs end far from the minimizer


def test_complex_keeps_points_nonnegative_and_merges_before_modulus():
    a = Barycenter([0.5], nu=1 + 3j, sigma=2.0, rng=0)
    b = Barycenter([0.5], nu=1 + 3j, sigma=2.0, rng=1)
    pts_a, pts_b = [], []
    for opt, store in ((a, pts_a), (b, pts_b)):
        for _ in range(100):
            xs = opt.ask(1)
            assert np.all(xs >= 0)
            store.append(xs[0])
            opt.tell(xs, [parabola(xs[0])])
    merged = a.merge(b)
    full = Barycenter([0.5], nu=1 + 3j)
    full.tell(np.vstack([pts_a, pts_b]), [parabola(x) for x in np.vstack([pts_a, pts_b])])
    # without rejections, merging equals the batch over the union
    if a.n_rejected == b.n_rejected == full.n_rejected == 0:
        assert_allclose(merged.eta, full.eta)
    assert np.all(merged.xhat >= 0)
    assert merged.gradient_estimate() is None


def test_complex_cancellation_guard_and_validation():
    opt = Barycenter([1.0], nu=1e-8 + 1j * np.pi)
    opt.tell([[1.0], [3.0]], [0.0, 1.0])  # second weight ~ -1 cancels the first
    assert opt.n_rejected == 1
    assert_allclose(opt.xhat, [1.0])
    with pytest.raises(ValueError, match="real-nu"):
        opt.merge(Barycenter([1.0]))
    with pytest.raises(ValueError, match="only available for real"):
        Barycenter([1.0], nu=1 + 1j, adapt_covariance=True)
    with pytest.raises(ValueError, match="positive"):
        Barycenter([1.0], nu=-1 + 1j)


# ------------------------------------------------------------------ #90 covariance
def test_weighted_covariance_matches_batch():
    rng = np.random.default_rng(0)
    xs = rng.normal(size=(200, 2)) * [1.0, 0.2]
    fs = np.array([quad(x) for x in xs])
    opt = Barycenter(xs[0], nu=0.5, adapt_covariance=True)
    opt.tell(xs, fs)
    w = np.exp(-0.5 * (fs - fs.min()))
    w /= w.sum()
    mu = w @ xs
    cov = (xs - mu).T @ np.diag(w) @ (xs - mu)
    assert_allclose(opt.xhat, mu)
    assert_allclose(opt.C, cov, atol=1e-12)


def test_adapted_curiosity_and_merge_covariance():
    opt = Barycenter([0.0, 0.0], sigma=0.3, adapt_covariance=True, rng=0)
    assert opt.curiosity_covariance() is None  # warm-up with isotropic sigma
    for _ in range(300):
        xs = opt.ask(2)
        opt.tell(xs, [quad(x) for x in xs])
    cov = opt.curiosity_covariance()
    assert cov.shape == (2, 2)
    assert np.all(np.linalg.eigvalsh(cov) >= opt.sigma_min**2 - 1e-15)
    assert_allclose(opt.xhat, [1, -2], atol=0.2)
    assert opt.gradient_estimate() is not None

    # merging covariances equals the covariance of the union
    rng = np.random.default_rng(1)
    pa, pb = rng.normal(size=(50, 2)), rng.normal(size=(70, 2)) + 1
    a = Barycenter(pa[0], nu=0.5, adapt_covariance=True)
    b = Barycenter(pb[0], nu=0.5, adapt_covariance=True)
    u = Barycenter(pa[0], nu=0.5, adapt_covariance=True)
    a.tell(pa, [quad(x) for x in pa])
    b.tell(pb, [quad(x) for x in pb])
    u.tell(np.vstack([pa, pb]), [quad(x) for x in np.vstack([pa, pb])])
    assert_allclose(a.merge(b).C, u.C, atol=1e-10)


# ------------------------------------------------------------------ #96 sigma schedules
def test_sigma_schedule_receives_evaluation_count_and_validates():
    calls = []

    def sigma(n):
        calls.append(n)
        return 0.5

    minimize(quad, [0, 0], iterations=4, sigma=sigma, rng=0)
    assert calls[-3:] == [1, 2, 3]  # first ask returns x0 without drawing
    with pytest.raises(ValueError, match="sigma"):
        Barycenter([0.0], sigma=lambda n: -1.0)
    opt = Barycenter([0.0], sigma=lambda n: 1.0 if n < 2 else -1.0, rng=0)
    opt.tell([[0.0], [1.0]], [0.0, 0.0])
    with pytest.raises(ValueError, match="sigma"):
        opt.ask(1)


def test_sigma_schedule_scales_curiosity():
    opt = Barycenter([0.0], sigma=schedules.geometric(1.0, 0.5), rng=0)
    opt.tell([[0.0]] * 10, [0.0] * 10)  # 10 evaluations -> sigma = 0.5**10
    xs = opt.ask(1000)
    assert np.std(xs) == pytest.approx(0.5**10, rel=0.1)


def test_sigma_schedule_improves_overview_banana():
    from examples.overview_experiments import EXPERIMENTS, run

    banana = EXPERIMENTS[0]
    with_schedule = np.median([banana.f(run(banana, s).xhat) for s in range(10)])
    fixed = np.median([banana.f(run(banana, s, decay=False).xhat) for s in range(10)])
    assert with_schedule < 0.5 * fixed


def test_gradient_estimate_with_sigma_schedule_on_linear_function():
    g = np.array([2.0, -1.0])
    opt = Barycenter(
        [0.0, 0.0], nu=1.0, sigma=lambda n: 0.2 if n < 5000 else 0.1, rng=0, grad_window=10_000
    )
    for _ in range(2):  # two asks with different sigma, same center (linear f moves xhat)
        opt.xhat = np.zeros(2)
        xs = opt.ask(5000)
        opt.tell(xs, xs @ g)
    assert_allclose(opt.gradient_estimate(), g, atol=0.15)


# ------------------------------------------------------------------ #97 overview examples
def test_overview_experiments_run_and_match_definitions():
    from examples import overview_experiments as ov

    assert ov.banana((1.0, 1.0)) == 0
    assert ov.canoe((0.0, 0.0)) == 0
    assert ov.canoe((0.1, -0.2)) > 0
    assert ov.perturbed_quadratic((0.0, 0.0)) == pytest.approx(2 / 24)
    for exp in ov.EXPERIMENTS:
        assert exp.f(ov.run(exp, seed=0).xhat) < exp.f(exp.x0)


# ------------------------------------------------------------------ #108 ESS
def test_ess_matches_batch_formula_and_limits():
    opt = Barycenter([0.0], nu=1.0)
    opt.tell([[0.0]] * 10, [0.0] * 10)
    assert opt.ess == pytest.approx(10)
    dominated = Barycenter([0.0], nu=1.0)
    dominated.tell([[0.0], [1.0], [2.0]], [0.0, 100.0, 100.0])
    assert dominated.ess == pytest.approx(1.0, abs=1e-12)

    rng = np.random.default_rng(0)
    xs = rng.normal(size=(30, 2))
    fs = np.array([quad(x) for x in xs])
    lam = 0.9
    opt = Barycenter(xs[0], nu=0.7, lambda_=lam)
    opt.tell(xs, fs)
    w = np.exp(-0.7 * fs) * lam ** np.arange(29, -1, -1)
    assert opt.ess == pytest.approx(w.sum() ** 2 / (w**2).sum())


def test_ess_merge_and_min_ess_stopping():
    rng = np.random.default_rng(1)
    pa, pb = rng.normal(size=(20, 2)), rng.normal(size=(25, 2))
    a, b, u = (Barycenter(p[0], nu=0.5) for p in (pa, pb, pa))
    a.tell(pa, [quad(x) for x in pa])
    b.tell(pb, [quad(x) for x in pb])
    u.tell(np.vstack([pa, pb]), [quad(x) for x in np.vstack([pa, pb])])
    assert a.merge(b).ess == pytest.approx(u.ess)
    res = minimize(quad, [0, 0], iterations=5000, nu=50.0, min_ess=1.5, window=20, rng=0)
    assert res.reason == "min_ess" and res.optimizer.ess < 1.5


# ------------------------------------------------------------------ #109 normalize
@pytest.mark.parametrize("a, b", [(100.0, 0.0), (0.01, 5.0), (3.0, -1e6)])
def test_normalize_is_affine_invariant(a, b):
    def scaled(x):
        return a * quad(x) + b

    ref = minimize(quad, [0, 0], iterations=300, nu=30.0, normalize=True, rng=0)
    out = minimize(scaled, [0, 0], iterations=300, nu=30.0, normalize=True, rng=0)
    assert_allclose(out.x, ref.x, rtol=1e-6, atol=1e-9)
    unnormalized = minimize(scaled, [0, 0], iterations=300, nu=30.0, rng=0)
    assert not np.allclose(unnormalized.x, ref.x)


def test_normalize_scale_is_frozen_after_warm_up():
    opt = Barycenter([0.0, 0.0], normalize=True, norm_window=10, rng=0)
    for _ in range(10):
        xs = opt.ask(1)
        opt.tell(xs, [quad(xs[0])])
    scale = opt.objective_scale
    for _ in range(20):
        xs = opt.ask(1)
        opt.tell(xs, [1e6 * quad(xs[0])])
    assert opt.objective_scale == scale
    with pytest.raises(ValueError, match="norm_window"):
        Barycenter([0.0], normalize=True, norm_window=1)


def test_normalized_merge_re_anchors_weights():
    a = Barycenter([0.0], nu=1.0, normalize=True)
    b = Barycenter([5.0], nu=1.0, normalize=True)
    a.tell([[0.0], [1.0]], [10.0, 12.0])  # anchor 10, scale 1
    b.tell([[5.0], [6.0]], [0.0, 2.0])  # anchor 0, scale 1: much better values
    merged = a.merge(b)
    # on a common anchor the better search dominates
    assert merged.xhat[0] > 4.9


# ------------------------------------------------------------------ #110 adapt_sigma
def test_adapt_sigma_reaches_high_precision():
    fixed = minimize(quad, [0, 0], max_evals=4000, iterations=4000, nu=1.0, rng=0)
    auto = minimize(quad, [0, 0], max_evals=4000, iterations=4000, nu=1.0, adapt_sigma=True, rng=0)
    assert quad(auto.x) < 0.1 * quad(fixed.x)
    opt = auto.optimizer
    # the rule keeps sigma where about success_target of the test points beat fbar
    assert abs(opt.n_success / opt.n_evals - opt.success_target) < 0.05


def test_adapt_sigma_grows_on_a_slope_and_validates():
    opt = Barycenter([0.0, 0.0], nu=1.0, sigma=0.01, adapt_sigma=True, rng=0)
    for _ in range(200):
        xs = opt.ask(1)
        opt.tell(xs, [float(xs[0] @ [1.0, 1.0])])  # linear: improving direction always exists
    assert opt.sigma_factor > 1
    with pytest.raises(ValueError, match="adapt_sigma"):
        Barycenter([1.0], nu=1 + 1j, adapt_sigma=True)
    with pytest.raises(ValueError, match="adapt_sigma"):
        Barycenter([1.0], adapt_sigma=True, sigma=lambda n: 0.1)
    with pytest.raises(ValueError, match="success_target"):
        Barycenter([1.0], adapt_sigma=True, success_target=1.0)


# ------------------------------------------------------------------ #111 restarts
def test_restarts_record_runs_and_respect_budget():
    res = minimize(quad, [0, 0], max_evals=3000, iterations=3000, patience=100, restarts=5, rng=0)
    assert 1 < len(res.runs) <= 6
    assert sum(r.n_evals for r in res.runs) == res.n_evals <= 3000
    assert res.f_best == min(r.f_best for r in res.runs)
    assert all(r.reason == "patience" for r in res.runs[:-1])
    no_restart = minimize(quad, [0, 0], max_evals=3000, iterations=3000, patience=100, rng=0)
    assert len(no_restart.runs) == 1


def test_perturbed_restarts_escape_local_minima():
    def wells(x):  # local minimum at 0 (value 0.5), global at 3 (value 0)
        x = float(np.asarray(x).ravel()[0])
        return min(0.5 + x**2, (x - 3.0) ** 2)

    kw = dict(max_evals=6000, iterations=6000, nu=30.0, sigma=0.1, adapt_sigma=True, normalize=True)
    single = [minimize(wells, [0.0], rng=s, **kw).f_best for s in range(5)]
    restarted = [
        minimize(
            wells,
            [0.0],
            rng=s,
            restarts=30,
            patience=100,
            restart_from="perturbed",
            restart_sigma_factor=2.0,
            restart_sigma_max=32.0,
            **kw,
        ).f_best
        for s in range(5)
    ]
    assert np.median(restarted) < 0.1 < np.median(single)
    with pytest.raises(ValueError):
        minimize(quad, [0, 0], restarts=-1)
    with pytest.raises(ValueError):
        minimize(quad, [0, 0], restarts=1, restart_from="random")


def test_restart_default_patience_and_callable_sigma():
    res = minimize(
        quad,
        [0, 0],
        max_evals=1500,
        iterations=1500,
        restarts=2,
        sigma=schedules.geometric(0.5, 0.999),
        rng=0,
    )
    assert res.runs[0].reason in ("patience", "max_evals")
    assert len(res.runs) >= 1


# ------------------------------------------------------------------ #106 complex stability
def test_complex_nu_has_no_heavy_tail_with_cancellation_guard():
    errs = np.array(
        [
            np.linalg.norm(minimize(parabola, [0.5, 0.5], iterations=2000, nu=1 + 5j, rng=s).x - 2)
            for s in range(20)
        ]
    )
    assert np.sum(errs > 0.5) <= 1
    assert np.median(errs) < 0.05


# ------------------------------------------------------------------ #119 Re(eta) estimator
def test_real_estimator_is_translation_equivariant_and_unconstrained():
    t = np.array([-7.0, 3.0])

    def shifted(x):
        return parabola(np.asarray(x) - t)

    kw = dict(iterations=500, nu=1 + 2j, complex_estimator="real")
    a = minimize(parabola, [0.5, 0.5], rng=0, **kw)
    b = minimize(shifted, np.array([0.5, 0.5]) + t, rng=0, **kw)
    assert_allclose(b.x, a.x + t, atol=1e-9)
    assert np.any(b.x < 0)  # no nonnegativity projection with Re(eta)
    assert_allclose(a.x, a.optimizer.eta.real)
    modulus = Barycenter([-1.0], nu=1 + 2j)
    assert modulus.x0[0] == 0.0  # the paper's |eta| keeps points nonnegative


def test_real_estimator_merge_and_validation():
    rng = np.random.default_rng(2)
    pa, pb = rng.normal(size=(20, 2)) - 3, rng.normal(size=(20, 2)) - 3
    kw = dict(nu=0.5 + 1j, complex_estimator="real", cancel_tol=1e-12)
    a, b, u = Barycenter(pa[0], **kw), Barycenter(pb[0], **kw), Barycenter(pa[0], **kw)
    a.tell(pa, [parabola(x) for x in pa])
    b.tell(pb, [parabola(x) for x in pb])
    both = np.vstack([pa, pb])
    u.tell(both, [parabola(x) for x in both])
    assert_allclose(a.merge(b).xhat, u.eta.real)
    with pytest.raises(ValueError, match="estimators"):
        a.merge(Barycenter(pa[0], nu=0.5 + 1j))
    with pytest.raises(ValueError, match="complex_estimator"):
        Barycenter([0.0], nu=1 + 1j, complex_estimator="phase")


# ------------------------------------------------------------------ #118 adaptive phase
def test_adaptive_phase_avoids_high_dimensional_collapse():
    d = 30
    c = 2.0 * np.ones(d)

    def sphere(x):
        return float(np.sum((np.asarray(x) - c) ** 2))

    def final(**kw):
        values = []
        for s in range(3):
            x0 = np.random.default_rng(s).uniform(0.5, 3.5, d)
            values.append(sphere(minimize(sphere, x0, iterations=500 * d, rng=s, **kw).x))
        return np.median(values)

    fixed = final(nu=1 + 2j)
    adaptive = final(nu=1 + 1j, adapt_phase=True)
    real = final(nu=1.0)
    assert fixed > 1  # coherence collapses with a fixed imaginary part
    assert adaptive < 0.1 and adaptive <= 1.2 * real


def test_adaptive_phase_uses_weighted_spread():
    opt = Barycenter([0.0], nu=1 + 1j, adapt_phase=True, complex_estimator="real")
    assert opt.phase_scale == 0
    assert opt._phase_adapted(1 + 1j, 1.0) == complex(1, 0)  # no spread yet: no phase
    opt.tell([[0.0], [1.0], [2.0]], [0.0, 1.0, 4.0])
    assert opt.phase_scale > 0
    assert opt._phase_adapted(1 + 1j, 3.0).imag == pytest.approx(3.0 / opt.phase_scale)
    with pytest.raises(ValueError, match="adapt_phase"):
        Barycenter([0.0], nu=1.0, adapt_phase=True)
