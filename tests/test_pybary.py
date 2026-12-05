from __future__ import annotations

import warnings

import numpy as np
import pytest
from numpy import array
from numpy.linalg import norm
from numpy.testing import assert_allclose

from pybary.pybary import bary_batch, bary_recursive

MATCH = "Oracle function must evaluate as a scalar value."


def shifted_quadratic(x):
    return (x[0] - 1) ** 2 + (x[1] + 2) ** 2


# --------------------------------------------------------------------- batch
def test_bary_batch_raise(batch_inputs_raise):
    with pytest.raises(ValueError, match=MATCH):
        bary_batch(batch_inputs_raise.oracle, batch_inputs_raise.xs, batch_inputs_raise.nu)


def test_bary_batch(batch_inputs):
    result = bary_batch(batch_inputs.oracle, batch_inputs.xs, batch_inputs.nu)
    assert_allclose(result, array([0.19557032, 0.19557032]))


def test_bary_batch_no_underflow():
    # weights exp(-3e4) underflow to zero without the LogSumExp shift (#73)
    result = bary_batch(lambda x: 1e4 + x[0], [[0, 0], [1, 1]], nu=3)
    expected = np.exp(-3) / (1 + np.exp(-3))
    assert_allclose(result, [expected, expected])


def test_bary_batch_no_overflow():
    result = bary_batch(lambda x: -1e4 + x[0], [[0, 0], [1, 1]], nu=3)
    assert np.all(np.isfinite(result))


def test_bary_batch_forgetting_factor():
    # equal f: weights are lambda**age, newest point weighs most (#78)
    xs = [[0.0], [1.0]]
    result = bary_batch(lambda x: 0.0, xs, nu=1, lambda_=0.5)
    assert_allclose(result, [1 / 1.5])


# ----------------------------------------------------------------- recursive
def test_bary_recur_raise(recur_inputs_raise):
    r = recur_inputs_raise
    with pytest.raises(ValueError, match=MATCH):
        bary_recursive(r.oracle, r.x0, r.nu, r.sigma, r.zeta, r.lambda_, r.iters)


def test_bary_recursive(recur_inputs):
    r = recur_inputs
    _, xhat = bary_recursive(r.oracle, r.x0, r.nu, r.sigma, r.zeta, r.lambda_, r.iters, rng=0)
    assert norm(xhat) < r.sigma


def test_recursive_keeps_shape_and_indexing_oracle():
    # (#72) estimate used to become (1, n) and break index-based oracles
    _, xhat = bary_recursive(shifted_quadratic, np.zeros(2), iterations=2000, rng=0)
    assert xhat.shape == (2,)
    assert_allclose(xhat, [1, -2], atol=0.1)


def test_recursive_accepts_list_x0():
    _, xhat = bary_recursive(shifted_quadratic, [0, 0], iterations=10, rng=0)
    assert xhat.shape == (2,)


@pytest.mark.parametrize("offset", [100.0, -300.0])
def test_recursive_no_nan_for_extreme_values(offset):
    # (#73) large f underflowed, very negative f overflowed
    center = 100.0 if offset > 0 else 0.0

    def oracle(x):
        return float(np.sum((x - center) ** 2)) + (0 if offset > 0 else offset)

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _, xhat = bary_recursive(oracle, np.zeros(2), sigma=5, iterations=3000, rng=0)
    assert np.all(np.isfinite(xhat))
    assert_allclose(xhat, [center, center], atol=1.0)


@pytest.mark.parametrize("value", [1, np.float32(1.0), np.float64(1.0), np.array(1.0)])
def test_recursive_accepts_numeric_scalars(value):
    # (#74)
    bary_recursive(lambda x: value, np.zeros(2), iterations=3, rng=0)


def test_recursive_oracle_call_count():
    # (#74, #75) one call for x0 plus one per iteration, no extra validation call
    calls = []

    def oracle(x):
        calls.append(x)
        return float(np.sum(x**2))

    bary_recursive(oracle, np.zeros(2), iterations=100, rng=0)
    assert len(calls) == 101
    assert_allclose(calls[0], [0, 0])


def test_recursive_x0_is_first_test_point():
    # (#75) with tiny curiosity around the minimizer, estimate stays at x0
    x0 = np.array([1.0, -2.0])
    _, xhat = bary_recursive(shifted_quadratic, x0, sigma=1e-6, iterations=50, rng=0)
    assert_allclose(xhat, x0, atol=1e-5)


def test_recursive_reproducible_with_seed():
    # (#78)
    a = bary_recursive(shifted_quadratic, [0, 0], iterations=50, rng=42)
    b = bary_recursive(shifted_quadratic, [0, 0], iterations=50, rng=42)
    assert a[0] == b[0]
    assert_allclose(a[1], b[1])


def test_zeta_mean_follows_previous_step():
    # (#77) paper: curiosity mean is +zeta * (xhat_{n-1} - xhat_{n-2})
    means = []

    class RecordingGenerator(np.random.Generator):
        def normal(self, loc=0.0, scale=1.0, size=None):
            if size[0]:
                means.append(np.broadcast_to(loc, size)[0].copy())
            return np.broadcast_to(loc, size) + 1.0  # deterministic unit move right

    rng = RecordingGenerator(np.random.PCG64(0))
    bary_recursive(lambda x: float(-x[0]), [0.0], zeta=0.5, iterations=3, rng=rng)
    # first mean is zero, later means point along the (positive) previous step
    assert means[0][0] == 0
    assert means[1][0] > 0 and means[2][0] > 0


def test_invalid_forgetting_factor():
    with pytest.raises(ValueError, match="lambda_"):
        bary_recursive(shifted_quadratic, [0, 0], lambda_=0, iterations=1)
