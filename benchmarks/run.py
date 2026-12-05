#!/usr/bin/env python
"""Benchmark suite: barycenter method vs standard derivative-free methods (#91).

The paper reports no numerical experiments; this suite fills that gap and doubles as a
regression check for the extensions.

Usage:
    uv sync --group benchmarks            # or: pip install scipy cma matplotlib
    uv run python benchmarks/run.py       # full run, writes benchmarks/results/
    uv run python benchmarks/run.py --quick   # small smoke run

Metrics (median over seeds):
- ``final``: true objective at each method's own recommendation (barycenter estimate
  ``xhat``, CMA-ES ``xfavorite``, Nelder-Mead ``x``, random search best measured point);
- ``best``: true objective of the best point evaluated (anytime curve over the budget).
For noisy variants the oracle returns ``f(x) + N(0, noise**2)``; metrics use the true ``f``.
"""

from __future__ import annotations

import argparse
import csv
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from pybary import minimize, schedules

# --------------------------------------------------------------------- functions


def sphere(x):
    return float(np.sum(x**2))


def rosenbrock(x):
    return float(np.sum(100 * (x[1:] - x[:-1] ** 2) ** 2 + (1 - x[:-1]) ** 2))


def rastrigin(x):
    return float(10 * x.size + np.sum(x**2 - 10 * np.cos(2 * np.pi * x)))


def ackley(x):
    n = x.size
    return float(
        -20 * np.exp(-0.2 * np.sqrt(np.sum(x**2) / n))
        - np.exp(np.sum(np.cos(2 * np.pi * x)) / n)
        + 20
        + np.e
    )


FUNCTIONS = {"sphere": sphere, "rosenbrock": rosenbrock, "rastrigin": rastrigin, "ackley": ackley}
NOISE = 0.1  # standard deviation of the noisy variants


# ----------------------------------------------------------------------- oracle


class Recorder:
    """Counts evaluations, adds noise, and records the best true value over time."""

    def __init__(self, f: Callable, budget: int, noise: float, rng: np.random.Generator):
        self.f, self.budget, self.noise, self.rng = f, budget, noise, rng
        self.n = 0
        self.best_true = np.inf
        self.curve: list[float] = []

    def __call__(self, x) -> float:
        x = np.asarray(x, dtype=float)
        true = self.f(x)
        if self.n < self.budget:
            self.n += 1
            self.best_true = min(self.best_true, true)
            self.curve.append(self.best_true)
        return true + (self.rng.normal(0, self.noise) if self.noise else 0.0)


# ---------------------------------------------------------------------- methods


def bary_default(rec, x0, budget, seed):
    res = minimize(rec, x0, max_evals=budget, iterations=budget, nu=1.0, sigma=0.5, rng=seed)
    return res.x


def bary_schedule(rec, x0, budget, seed):
    nu = schedules.geometric(1.0, 1.0 + 5.0 / budget, max_value=100.0)
    res = minimize(rec, x0, max_evals=budget, iterations=budget, nu=nu, sigma=0.5, rng=seed)
    return res.x


def bary_momentum(rec, x0, budget, seed):
    res = minimize(
        rec, x0, max_evals=budget, iterations=budget, nu=1.0, sigma=0.5, zeta=0.6, rng=seed
    )
    return res.x


def bary_sigma_decay(rec, x0, budget, seed):
    # sigma from 0.5 down to 0.05 over the budget (geometric), as in the overview's experiments
    sigma = schedules.geometric(0.5, 0.1 ** (1.0 / budget))
    res = minimize(rec, x0, max_evals=budget, iterations=budget, nu=1.0, sigma=sigma, rng=seed)
    return res.x


def bary_auto_sigma(rec, x0, budget, seed):
    res = minimize(
        rec,
        x0,
        max_evals=budget,
        iterations=budget,
        nu=1.0,
        sigma=0.5,
        adapt_sigma=True,
        rng=seed,
    )
    return res.x


def bary_norm_auto(rec, x0, budget, seed):
    res = minimize(
        rec,
        x0,
        max_evals=budget,
        iterations=budget,
        nu=30.0,
        sigma=0.5,
        normalize=True,
        adapt_sigma=True,
        rng=seed,
    )
    return res.x


def bary_norm_auto_restarts(rec, x0, budget, seed):
    res = minimize(
        rec,
        x0,
        max_evals=budget,
        iterations=budget,
        nu=30.0,
        sigma=0.5,
        normalize=True,
        adapt_sigma=True,
        restarts=50,
        restart_from="perturbed",
        restart_sigma_factor=2.0,
        rng=seed,
    )
    return res.x


def bary_adaptive(rec, x0, budget, seed):
    res = minimize(
        rec,
        x0,
        max_evals=budget,
        iterations=budget,
        nu=1.0,
        sigma=0.5,
        adapt_covariance=True,
        rng=seed,
    )
    return res.x


def bary_complex(rec, x0, budget, seed):
    # Re(eta) needs no x >= 0 (#119); adapt_phase keeps Im(nu) * sd_w(f) = 1 (#118)
    res = minimize(
        rec,
        x0,
        max_evals=budget,
        iterations=budget,
        nu=1.0 + 1.0j,
        adapt_phase=True,
        complex_estimator="real",
        sigma=0.5,
        rng=seed,
    )
    return res.x


def nelder_mead(rec, x0, budget, seed):
    from scipy.optimize import minimize as sp_minimize

    res = sp_minimize(rec, x0, method="Nelder-Mead", options={"maxfev": budget, "adaptive": True})
    return res.x


def cma_es(rec, x0, budget, seed):
    import cma

    es = cma.CMAEvolutionStrategy(
        list(x0), 1.0, {"seed": seed + 1, "maxfevals": budget, "verbose": -9}
    )
    while not es.stop() and rec.n < budget:
        xs = es.ask()
        es.tell(xs, [rec(x) for x in xs])
    return np.asarray(es.result.xfavorite)


def random_search(rec, x0, budget, seed):
    rng = np.random.default_rng(10_000 + seed)
    best_x, best_f = np.asarray(x0, dtype=float), rec(x0)
    for _ in range(budget - 1):
        x = rng.uniform(-5, 5, size=len(x0))
        f = rec(x)
        if f < best_f:
            best_x, best_f = x, f
    return best_x


METHODS = {
    "bary": bary_default,
    "bary+schedule": bary_schedule,
    "bary+momentum": bary_momentum,
    "bary+sigma-decay": bary_sigma_decay,
    "bary+auto-sigma": bary_auto_sigma,
    "bary+norm+auto": bary_norm_auto,
    "bary+norm+auto+restarts": bary_norm_auto_restarts,
    "bary+adaptive-cov": bary_adaptive,
    "bary+complex-nu": bary_complex,
    "nelder-mead": nelder_mead,
    "cma-es": cma_es,
    "random": random_search,
}


# ------------------------------------------------------------------------ runner


@dataclass
class Row:
    function: str
    noisy: bool
    dim: int
    method: str
    seed: int
    final: float
    best: float
    best_25: float
    best_50: float
    seconds: float


def load_rows(path: Path) -> list[Row]:
    with open(path, newline="") as fh:
        return [
            Row(
                r["function"],
                r["noisy"] == "True",
                int(r["dim"]),
                r["method"],
                int(r["seed"]),
                float(r["final"]),
                float(r["best"]),
                float(r["best_25"]),
                float(r["best_50"]),
                float(r["seconds"]),
            )
            for r in csv.DictReader(fh)
        ]


def run(dims, seeds, budget_per_dim, out_dir: Path, methods: list[str] | None = None) -> list[Row]:
    """Run the suite; with ``methods``, rerun only those and merge into the existing CSV."""
    selected = {m: METHODS[m] for m in (methods or METHODS)}
    rows = []
    for fname, f in FUNCTIONS.items():
        for noisy in (False, True):
            for dim in dims:
                budget = budget_per_dim * dim
                for seed in range(seeds):
                    x0 = np.random.default_rng(seed).uniform(-3, 3, size=dim)
                    for mname, method in selected.items():
                        noise_rng = np.random.default_rng(1_000 + seed)
                        rec = Recorder(f, budget, NOISE if noisy else 0.0, noise_rng)
                        t0 = time.perf_counter()
                        x = method(rec, x0, budget, seed)
                        dt = time.perf_counter() - t0
                        curve = rec.curve + [rec.best_true] * (budget - len(rec.curve))
                        rows.append(
                            Row(
                                fname,
                                noisy,
                                dim,
                                mname,
                                seed,
                                f(np.asarray(x, dtype=float)),
                                curve[-1],
                                curve[budget // 4 - 1],
                                curve[budget // 2 - 1],
                                dt,
                            )
                        )
                print(f"done: {fname:<10} noisy={noisy!s:<5} dim={dim}", flush=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    if methods and (out_dir / "results.csv").exists():
        kept = [r for r in load_rows(out_dir / "results.csv") if r.method not in selected]
        rows = kept + rows
        order = list(METHODS)
        rows.sort(key=lambda r: (r.function, r.noisy, r.dim, r.seed, order.index(r.method)))
    with open(out_dir / "results.csv", "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(Row.__dataclass_fields__.keys())
        for r in rows:
            writer.writerow(r.__dict__.values())
    return rows


def summarize(rows: list[Row], budget_per_dim: int, seeds: int, out_dir: Path) -> str:
    methods = list(METHODS)
    lines = [
        "# Benchmark results",
        "",
        f"Budget: {budget_per_dim} x dim evaluations. Median over {seeds} seeds. "
        f"x0 ~ U(-3, 3)^dim (same for all methods). Noisy variants add N(0, {NOISE}^2). "
        "All minima are 0. Lower is better; **bold** is the best per row.",
        "",
        "Barycenter settings: `nu=1`, `sigma=0.5`; schedule = geometric `nu` up to 100; "
        "momentum = `zeta=0.6`; sigma-decay = geometric `sigma` from 0.5 to 0.05 over the budget; "
        "auto-sigma = `adapt_sigma=True`; norm+auto = `normalize=True, nu=30, adapt_sigma=True`; "
        "+restarts = perturbed restarts (`restart_sigma_factor=2`, default patience 30*dim); "
        "complex-nu = `nu=1+1j, adapt_phase=True, complex_estimator='real'`; "
        "adaptive-cov = `adapt_covariance=True`. "
        "Settings are the same for every function (no per-problem tuning).",
        "",
    ]
    for metric, title in (
        ("final", "Objective at each method's recommendation"),
        ("best", "Best objective among evaluated points"),
    ):
        lines += [f"## {title}", ""]
        lines.append("| function | noisy | dim | " + " | ".join(methods) + " |")
        lines.append("|---|---|---|" + "---|" * len(methods))
        keys = sorted(
            {(r.function, r.noisy, r.dim) for r in rows},
            key=lambda k: (list(FUNCTIONS).index(k[0]), k[1], k[2]),
        )
        for fn, noisy, dim in keys:
            meds = []
            for m in methods:
                vals = [
                    getattr(r, metric)
                    for r in rows
                    if (r.function, r.noisy, r.dim, r.method) == (fn, noisy, dim, m)
                ]
                meds.append(float(np.median(vals)))
            best = min(meds)
            cells = [f"**{v:.3g}**" if v == best else f"{v:.3g}" for v in meds]
            lines.append(
                f"| {fn} | {'yes' if noisy else 'no'} | {dim} | " + " | ".join(cells) + " |"
            )
        lines.append("")
    lines += ["## Mean wall time per run (s)", ""]
    lines.append("| " + " | ".join(methods) + " |")
    lines.append("|" + "---|" * len(methods))
    lines.append(
        "| "
        + " | ".join(f"{np.mean([r.seconds for r in rows if r.method == m]):.2f}" for m in methods)
        + " |"
    )
    text = "\n".join(lines) + "\n"
    notes = Path(__file__).parent / "OBSERVATIONS.md"
    if notes.exists():
        text += "\n" + notes.read_text()
    (out_dir / "RESULTS.md").write_text(text)
    return text


def plot(rows: list[Row], out_dir: Path, dim: int) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    fig, axes = plt.subplots(1, len(FUNCTIONS), figsize=(4 * len(FUNCTIONS), 3.4))
    fractions = [0.25, 0.5, 1.0]
    for ax, fn in zip(axes, FUNCTIONS):
        for m in METHODS:
            sel = [
                r
                for r in rows
                if r.function == fn and not r.noisy and r.dim == dim and r.method == m
            ]
            if not sel:
                continue
            ys = [
                np.median([r.best_25 for r in sel]),
                np.median([r.best_50 for r in sel]),
                np.median([r.best for r in sel]),
            ]
            ax.plot(fractions, np.maximum(ys, 1e-12), marker="o", label=m)
        ax.set_yscale("log")
        ax.set_title(f"{fn} (dim {dim})")
        ax.set_xlabel("fraction of budget")
    axes[0].set_ylabel("best f (median)")
    axes[-1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out_dir / f"curves_dim{dim}.png", dpi=120)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default=str(Path(__file__).parent / "results"))
    ap.add_argument(
        "--methods",
        nargs="+",
        choices=list(METHODS),
        help="rerun only these methods and merge them into the existing results.csv",
    )
    a = ap.parse_args()
    if a.quick:
        dims, seeds, budget = [2], 2, 100
    else:
        dims, seeds, budget = [2, 10, 30], 5, 500
    out = Path(a.out)
    rows = run(dims, seeds, budget, out, a.methods)
    print(summarize(rows, budget, seeds, out))
    plot(rows, out, dims[min(1, len(dims) - 1)])


if __name__ == "__main__":
    main()
