"""scipy interface, parallel evaluation and adaptive-control example (#112, #113, #114)."""

from __future__ import annotations

import pickle
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np
import pytest
from numpy.testing import assert_allclose

from pybary import averaged, minimize, parallel_minimize, scipy_method
from pybary.scipy_method import _bounds_to_box


def quad(x):
    return float(np.sum((np.asarray(x) - np.array([1.0, -2.0])) ** 2))


def shifted(x, c):
    return float(np.sum((np.asarray(x) - c) ** 2))


# ------------------------------------------------------------------ #112 scipy
def test_scipy_minimize_with_custom_method():
    optimize = pytest.importorskip("scipy.optimize")
    res = optimize.minimize(
        quad,
        [0.0, 0.0],
        method=scipy_method,
        options={"maxfev": 3000, "adapt_sigma": True, "rng": 0},
    )
    assert isinstance(res, optimize.OptimizeResult)
    assert_allclose(res.x, [1, -2], atol=0.1)
    assert res.fun == pytest.approx(quad(res.x))
    assert res.nfev == 3001  # budget + one evaluation of the estimate
    assert res.success is False and res.status == 1 and "max_evals" in res.message
    assert res.f_best <= quad(res.x_best) + 1e-12


def test_scipy_args_bounds_and_convergence():
    optimize = pytest.importorskip("scipy.optimize")
    c = np.array([3.0, 3.0])
    res = optimize.minimize(
        shifted,
        [0.0, 0.0],
        args=(c,),
        method=scipy_method,
        bounds=[(-1, 1), (None, 2)],
        options={"maxiter": 20_000, "xatol": 1e-4, "rng": 0},
    )
    assert np.all(res.x <= np.array([1.0, 2.0]) + 1e-12)
    assert_allclose(res.x, [1, 2], atol=0.1)
    assert res.success and res.message == "stopped by xtol"
    res = optimize.minimize(
        shifted,
        [0.0, 0.0],
        args=(c,),
        method=scipy_method,
        bounds=optimize.Bounds([-1, -1], [1, 1]),
        options={"maxfev": 2000, "rng": 0},
    )
    assert np.all(np.abs(res.x) <= 1 + 1e-12)


def test_scipy_callback_and_constraints():
    optimize = pytest.importorskip("scipy.optimize")
    seen = []

    def callback(xk):
        seen.append(xk)
        if len(seen) == 7:
            raise StopIteration

    res = optimize.minimize(
        quad, [0.0, 0.0], method=scipy_method, callback=callback, options={"maxfev": 1000}
    )
    assert len(seen) == 7 and res.message == "stopped by callback"
    with pytest.raises(ValueError, match="constraints"):
        scipy_method(quad, [0.0, 0.0], constraints=[{"type": "eq", "fun": quad}])


def test_scipy_method_without_scipy(monkeypatch):
    monkeypatch.setitem(sys.modules, "scipy.optimize", None)
    res = scipy_method(quad, [0.0, 0.0], maxfev=500, rng=0)
    assert isinstance(res, dict) and res.nfev == 501 and res.x.shape == (2,)
    with pytest.raises(AttributeError):
        res.missing
    with pytest.raises(ValueError, match="one"):
        _bounds_to_box([(0, 1)], 2)


# ------------------------------------------------------------------ #113 parallel
def test_map_parameter_matches_serial_and_runs_in_processes():
    kw = dict(iterations=200, batch_size=4, rng=0)
    serial = minimize(quad, [0, 0], **kw)
    with ThreadPoolExecutor(4) as pool:
        threaded = minimize(quad, [0, 0], map=pool.map, **kw)
    assert_allclose(threaded.x, serial.x)
    with ProcessPoolExecutor(2) as pool:
        processes = minimize(np.linalg.norm, [1.0, 1.0], map=pool.map, repeats=2, **kw)
    assert processes.n_evals == 2 * 200 * 4
    assert np.linalg.norm(processes.x) < 0.5
    assert pickle.loads(pickle.dumps(averaged(np.linalg.norm, 3)))([3.0, 4.0]) == 5.0


def test_parallel_minimize_merges_runs():
    with ThreadPoolExecutor(4) as pool:
        res = parallel_minimize(quad, [0, 0], n_runs=4, executor=pool, iterations=500, rng=1)
        again = parallel_minimize(quad, [0, 0], n_runs=4, executor=pool, iterations=500, rng=1)
    assert res.reason == "merged" and len(res.runs) == 4
    assert res.n_evals == 4 * 500 and res.optimizer.n_evals == 2000
    assert res.f_best == min(r.f_best for r in res.runs)
    assert_allclose(res.x, again.x)
    assert_allclose(res.x, [1, -2], atol=0.1)
    single = [r.x for r in res.runs]
    assert np.linalg.norm(res.x - [1, -2]) <= max(np.linalg.norm(x - [1, -2]) for x in single)
    with pytest.raises(ValueError):
        parallel_minimize(quad, [0, 0], n_runs=0)


def test_parallel_minimize_default_process_pool():
    res = parallel_minimize(np.linalg.norm, [1.0, 1.0], n_workers=2, iterations=300, rng=0)
    assert len(res.runs) == 2 and np.linalg.norm(res.x) < 0.5


# ------------------------------------------------------------------ #114 adaptive control
def test_forgetting_factor_tracks_optimal_gain():
    from examples.adaptive_control import episode_cost, optimal_gain, tracking_error

    assert optimal_gain(0.7) < optimal_gain(1.5)  # more unstable plant needs more gain
    assert episode_cost(5.0, 1.0) == 1e12  # unstable closed loop is capped
    assert tracking_error(0.95, episodes=1500) < 0.5 * tracking_error(1.0, episodes=1500)
