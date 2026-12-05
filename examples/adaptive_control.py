#!/usr/bin/env python
"""Direct adaptive control with a time-varying cost (#114).

The 2021 overview (arXiv:2102.10467) proposes direct adaptive control as the main application
of the barycenter method: the controller is tuned from cost measurements alone (a 0-order
oracle), and the cost changes over time because the plant does.

Plant (first order, unknown and slowly drifting):

    y[t+1] = a_e * y[t] + u[t] + w[t],    w[t] ~ N(0, 0.05^2)

Controller: u[t] = -k * y[t]. Each *episode* e runs the closed loop for ``STEPS`` steps from
y = 1 with one gain ``k`` and returns the average cost ``y^2 + RHO * u^2``. The parameter
``a_e`` drifts over the episodes, so the best gain ``k*(a_e)`` drifts too. Every episode is one
test point for the barycenter; with ``lambda_ < 1`` old episodes are forgotten and the estimate
follows ``k*``, while ``lambda_ = 1`` keeps averaging over the whole history and falls behind.
"""

from __future__ import annotations

import numpy as np

from pybary import Barycenter

STEPS = 30
RHO = 0.1
NOISE = 0.05
EPISODES = 3000


def plant_parameter(episode: int) -> float:
    """Open-loop pole drifting between 0.7 (stable) and 1.5 (unstable)."""
    return 1.1 + 0.4 * np.sin(2 * np.pi * episode / 1500)


def episode_cost(k: float, a: float, rng: np.random.Generator | None = None) -> float:
    """Average cost of one closed-loop episode with gain ``k`` (noisy if ``rng`` is given)."""
    y, cost = 1.0, 0.0
    for _ in range(STEPS):
        u = -k * y
        cost += y * y + RHO * u * u
        y = a * y + u + (rng.normal(0.0, NOISE) if rng is not None else 0.0)
        if abs(y) > 1e6:  # unstable gain: cap the cost instead of overflowing
            return 1e12
    return cost / STEPS


def optimal_gain(a: float) -> float:
    """Best gain for the noise-free cost, by a fine grid search (for reference only)."""
    grid = np.linspace(0.0, 2.5, 2501)
    return float(grid[np.argmin([episode_cost(k, a) for k in grid])])


def run(lambda_: float, seed: int = 0, episodes: int = EPISODES):
    """Tune the gain online; returns the per-episode estimates and optimal gains."""
    rng = np.random.default_rng(seed)
    # costs vary by about 0.01 near the optimum, so a large nu is needed to separate gains
    opt = Barycenter([1.0], nu=300.0, sigma=0.2, lambda_=lambda_, rng=seed)
    estimates, optima = [], []
    for e in range(episodes):
        a = plant_parameter(e)
        k = opt.ask(1)
        opt.tell(k, [episode_cost(float(k[0, 0]), a, rng)])
        estimates.append(float(opt.xhat[0]))
        optima.append(optimal_gain(a) if e % 25 == 0 else np.nan)
    return np.array(estimates), np.array(optima)


def tracking_error(lambda_: float, seed: int = 0, episodes: int = EPISODES) -> float:
    """Mean |k_hat - k*| over the second half of the run (steady state)."""
    est, opt = run(lambda_, seed, episodes)
    mask = ~np.isnan(opt)
    mask[: episodes // 2] = False
    return float(np.mean(np.abs(est[mask] - opt[mask])))


def plot(path: str) -> None:
    """Save a figure of the estimated vs optimal gain for lambda_ = 1 and 0.95."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    episodes = np.arange(EPISODES)
    fig, ax = plt.subplots(figsize=(8, 3.5))
    for lam, color in ((1.0, "tab:red"), (0.95, "tab:blue")):
        est, opt = run(lam)
        ax.plot(episodes, est, color=color, lw=1, label=f"estimate, lambda_ = {lam}")
    mask = ~np.isnan(opt)
    ax.plot(episodes[mask], opt[mask], "k--", lw=1.5, label="optimal gain k*")
    ax.set_xlabel("episode")
    ax.set_ylabel("gain k")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=120)


if __name__ == "__main__":
    import sys

    for lam in (1.0, 0.98, 0.95, 0.9):
        print(f"lambda_ = {lam:<5} mean |k_hat - k*| = {tracking_error(lam):.3f}")
    if len(sys.argv) > 1:
        plot(sys.argv[1])
