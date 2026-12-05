#!/usr/bin/env python
"""Analysis of the complex-nu (stationary phase) variant (#117).

Usage:
    uv sync --group benchmarks
    uv run python benchmarks/complex_nu_analysis.py            # writes docs/images/complex_nu_*.png
    uv run python benchmarks/complex_nu_analysis.py --quick    # fewer seeds

Each experiment prints a table and (when matplotlib is available) saves a figure. The
discussion of the results is in docs/complex_nu.md.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from pybary import Barycenter, PartialOracle, minimize

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "docs" / "images"


def _plt():
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        return plt
    except ImportError:  # pragma: no cover
        return None


class RealPartBarycenter(Barycenter):
    """Complex-nu variant with the estimate ``Re(eta)`` instead of ``|eta|``.

    ``Re(eta)`` is translation-equivariant and needs no nonnegative coordinates; it is
    analysed here as an alternative to the paper's modulus.
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.project = lambda x: x  # no nonnegativity needed

    def _update_complex(self, x, log_w):
        super()._update_complex(x, log_w)
        self.xhat = self.eta.real.copy()


def run_search(f, x0, nu, iterations, seed, estimator="modulus", **kwargs):
    cls = RealPartBarycenter if estimator == "real" else Barycenter
    opt = cls(x0, nu=nu, rng=seed, **kwargs)
    for _ in range(iterations):
        xs = opt.ask(1)
        opt.tell(xs, [f(xs[0])])
    return opt


# --------------------------------------------------------------------------- A
def discount_factor(samples: int = 200_000) -> dict:
    """E[w] for a linear f, complex vs real nu, against exp(-q^2 sigma^2 g^2 / 2)."""
    rng = np.random.default_rng(0)
    r, q, sigma = 1.0, 2.0, 0.5
    z = rng.normal(0, sigma, samples)
    slopes = np.linspace(0, 3, 13)
    empirical, theory = [], []
    for g in slopes:
        complex_mean = np.mean(np.exp(-(r + 1j * q) * g * z))
        real_mean = np.mean(np.exp(-r * g * z))
        empirical.append(abs(complex_mean) / real_mean)
        theory.append(np.exp(-(q**2) * sigma**2 * g**2 / 2))
    print("\nA. Discount of test points by the gradient (linear f, r=1, q=2, sigma=0.5)")
    print(f"{'|grad f|':>9} {'empirical':>10} {'theory':>10}")
    for g, e, t in zip(slopes, empirical, theory):
        print(f"{g:>9.2f} {e:>10.4f} {t:>10.4f}")
    plt = _plt()
    if plt:
        fig, ax = plt.subplots(figsize=(5, 3.2))
        ax.plot(slopes, theory, "k-", label=r"theory $e^{-q^2\sigma^2|\nabla f|^2/2}$")
        ax.plot(slopes, empirical, "o", label="Monte Carlo")
        ax.set_xlabel(r"$|\nabla f|$")
        ax.set_ylabel("relative expected weight")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(FIG_DIR / "complex_nu_discount.png", dpi=120)
    return {"slopes": slopes.tolist(), "empirical": empirical, "theory": theory}


# --------------------------------------------------------------------------- B
def coherence_vs_dimension(samples: int = 20_000) -> dict:
    """|E w| / E|w| near a minimum (f = |z|^2), fixed q vs q scaled with 1/sqrt(d)."""
    rng = np.random.default_rng(1)
    r, sigma, q2 = 1.0, 0.5, 2.0
    kappa = 4 * q2**2 * sigma**4 / (1 + 2 * r * sigma**2) ** 2 * 2  # matches q=2 at d=2
    dims = [1, 2, 5, 10, 20, 30, 50]
    out = {"dims": dims, "fixed": [], "fixed_theory": [], "scaled": [], "scaled_theory": []}
    print("\nB. Phase coherence |E w| / E|w| at a minimum (f = |z|^2, r=1, sigma=0.5)")
    print(f"{'dim':>4} {'q=2 emp':>9} {'theory':>8} {'q~1/sqrt(d) emp':>16} {'theory':>8}")
    for d in dims:
        f = np.sum(rng.normal(0, sigma, (samples, d)) ** 2, axis=1)
        q_scaled = np.sqrt(kappa / d) * (1 + 2 * r * sigma**2) / (2 * sigma**2)
        row = []
        for q in (q2, q_scaled):
            w = np.exp(-(r + 1j * q) * f)
            emp = abs(w.mean()) / np.abs(w).mean()
            th = (1 + 4 * q**2 * sigma**4 / (1 + 2 * r * sigma**2) ** 2) ** (-d / 4)
            row += [emp, th]
        out["fixed"].append(row[0])
        out["fixed_theory"].append(row[1])
        out["scaled"].append(row[2])
        out["scaled_theory"].append(row[3])
        print(f"{d:>4} {row[0]:>9.4f} {row[1]:>8.4f} {row[2]:>16.4f} {row[3]:>8.4f}")
    plt = _plt()
    if plt:
        fig, ax = plt.subplots(figsize=(5, 3.2))
        ax.semilogy(dims, out["fixed_theory"], "C0-", label="q = 2 (theory)")
        ax.semilogy(dims, out["fixed"], "C0o", label="q = 2 (Monte Carlo)")
        ax.semilogy(dims, out["scaled_theory"], "C1-", label=r"q $\propto 1/\sqrt{d}$ (theory)")
        ax.semilogy(dims, out["scaled"], "C1s", label=r"q $\propto 1/\sqrt{d}$ (Monte Carlo)")
        ax.set_xlabel("dimension d")
        ax.set_ylabel("coherence |E w| / E|w|")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(FIG_DIR / "complex_nu_coherence.png", dpi=120)
    return out


# --------------------------------------------------------------------------- C
def search_vs_dimension(seeds: int) -> dict:
    """Sphere centred at 2*ones (inside x >= 0), budget 500*d."""
    dims = [2, 5, 10, 20, 30]
    sigma, r = 0.5, 1.0
    kappa = 4 * 2.0**2 * sigma**4 / (1 + 2 * r * sigma**2) ** 2 * 2

    def variants(d):
        q_scaled = np.sqrt(kappa / d) * (1 + 2 * r * sigma**2) / (2 * sigma**2)
        return {
            "real nu=1": 1.0,
            "complex q=2": 1 + 2j,
            "complex q~1/sqrt(d)": complex(1, q_scaled),
            "adapt_phase c=1": (1 + 1j, {"adapt_phase": True}),
        }

    out: dict = {"dims": dims}
    print("\nC. Search on the sphere centred at 2*ones: median f(xhat) [runs with f > 1]")
    header = list(variants(2))
    print(f"{'dim':>4} " + " ".join(f"{h:>26}" for h in header))
    for d in dims:
        c = 2.0 * np.ones(d)

        def f(x, c=c):
            return float(np.sum((x - c) ** 2))

        cells = []
        for name, spec in variants(d).items():
            nu, extra = spec if isinstance(spec, tuple) else (spec, {})
            vals, rejected = [], []
            for s in range(seeds):
                x0 = np.random.default_rng(s).uniform(0.5, 3.5, d)
                opt = run_search(f, x0, nu, 500 * d, s, sigma=sigma, **extra)
                vals.append(f(opt.xhat))
                rejected.append(opt.n_rejected)
            vals = np.array(vals)
            out.setdefault(name, []).append(float(np.median(vals)))
            fails = int((vals > 1).sum())
            cells.append(
                f"{np.median(vals):>10.3g} [{fails}/{seeds}] rej {np.median(rejected):>5.0f}"
            )
        print(f"{d:>4} " + " ".join(f"{c:>26}" for c in cells))
    plt = _plt()
    if plt:
        fig, ax = plt.subplots(figsize=(5, 3.2))
        for name in header:
            ax.semilogy(dims, out[name], "o-", label=name)
        ax.set_xlabel("dimension d")
        ax.set_ylabel("median f(xhat)")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(FIG_DIR / "complex_nu_dimension.png", dpi=120)
    return out


# --------------------------------------------------------------------------- D
def bias_vs_q(seeds: int) -> dict:
    """Asymmetric 1-D valley: minimizer 2, steep on the left, flat on the right."""

    def f(x):
        u = float(x[0]) - 2.0
        return 10 * u * u if u < 0 else 0.1 * u * u

    qs = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0]
    out: dict = {"q": qs, "median_error": [], "failures": []}
    print("\nD. Asymmetric valley (minimizer 2): median |xhat - 2| vs Im(nu), Re(nu)=1")
    print(f"{'q':>5} {'median err':>11} {'p90':>8} {'runs > 0.5 away':>16}")
    for q in qs:
        errs = np.array(
            [
                abs(
                    run_search(f, [0.5], complex(1, q) if q else 1.0, 2000, s, sigma=0.5).xhat[0]
                    - 2
                )
                for s in range(seeds)
            ]
        )
        out["median_error"].append(float(np.median(errs)))
        out["failures"].append(int((errs > 0.5).sum()))
        p90, fails = np.quantile(errs, 0.9), int((errs > 0.5).sum())
        print(f"{q:>5} {np.median(errs):>11.4f} {p90:>8.3f} {fails:>10}/{seeds}")
    return out


# --------------------------------------------------------------------------- E
def estimator_and_offset(seeds: int) -> dict:
    """|eta| vs Re(eta) as the minimizer moves away from the origin (2-D parabola)."""
    offsets = [0.3, 1.0, 3.0, 10.0, 100.0]
    out: dict = {"offset": offsets, "modulus": [], "real": [], "real_nu": []}
    print("\nE. Estimator vs position of the minimizer c*ones (2-D, nu=1+2j): median |xhat - c|")
    print(f"{'c':>6} {'|eta|':>9} {'Re(eta)':>9} {'real nu':>9}")
    for c in offsets:
        target = c * np.ones(2)

        def f(x, t=target):
            return float(np.sum((x - t) ** 2))

        row = {}
        for key, estimator, nu in (
            ("modulus", "modulus", 1 + 2j),
            ("real", "real", 1 + 2j),
            ("real_nu", "modulus", 1.0),
        ):
            errs = []
            for s in range(seeds):
                x0 = target + np.random.default_rng(s).uniform(-1.5, 1.5, 2)
                x0 = np.maximum(x0, 0.0)
                opt = run_search(f, x0, nu, 2000, s, estimator=estimator, sigma=0.5)
                errs.append(np.linalg.norm(opt.xhat - target))
            row[key] = float(np.median(errs))
            out[key].append(row[key])
        print(f"{c:>6} {row['modulus']:>9.4f} {row['real']:>9.4f} {row['real_nu']:>9.4f}")
    return out


# --------------------------------------------------------------------------- F
def noise_sensitivity(seeds: int) -> dict:
    """2-D parabola at (2, 2) with additive Gaussian measurement noise."""
    levels = [0.0, 0.1, 0.3, 1.0]
    out: dict = {"noise": levels, "real": [], "complex": [], "real_fail": [], "complex_fail": []}
    print("\nF. Measurement noise (2-D parabola, minimizer (2,2)): median |xhat - x*| [runs > 0.5]")
    print(f"{'noise':>6} {'real nu=1':>18} {'nu=1+2j':>18}")
    for level in levels:
        row = []
        for key, nu in (("real", 1.0), ("complex", 1 + 2j)):
            errs = []
            for s in range(seeds):
                noise = np.random.default_rng(1000 + s)

                def f(x, noise=noise, level=level):
                    return float(np.sum((x - 2.0) ** 2) + level * noise.normal())

                opt = run_search(f, [0.5, 0.5], nu, 2000, s, sigma=0.5)
                errs.append(np.linalg.norm(opt.xhat - 2.0))
            errs = np.array(errs)
            out[key].append(float(np.median(errs)))
            out[key + "_fail"].append(int((errs > 0.5).sum()))
            row.append(f"{np.median(errs):>8.4f} [{int((errs > 0.5).sum())}/{seeds}]")
        print(f"{level:>6} " + " ".join(f"{c:>18}" for c in row))
    return out


# --------------------------------------------------------------------------- G
def guard_effect(seeds: int) -> dict:
    """Failure rate with and without the cancellation guard, 2-D parabola at (2,2)."""

    def f(x):
        return float(np.sum((x - 2.0) ** 2))

    out: dict = {}
    print("\nG. Cancellation guard (2-D parabola): runs ending > 0.5 away / median error")
    print(f"{'nu':>8} {'tol=1e-6':>18} {'tol=0.5 (default)':>18}")
    for q in (2.0, 5.0, 10.0):
        cells = []
        for tol in (1e-6, 0.5):
            errs = np.array(
                [
                    np.linalg.norm(
                        run_search(
                            f, [0.5, 0.5], complex(1, q), 2000, s, sigma=0.5, cancel_tol=tol
                        ).xhat
                        - 2
                    )
                    for s in range(seeds)
                ]
            )
            out[f"q={q},tol={tol}"] = [int((errs > 0.5).sum()), float(np.median(errs))]
            cells.append(f"{int((errs > 0.5).sum()):>3}/{seeds}  {np.median(errs):.4f}")
        print(f"{'1+' + str(int(q)) + 'j':>8} " + " ".join(f"{c:>18}" for c in cells))
    return out


# --------------------------------------------------------------------------- H
def theorem3_sampling_model() -> dict:
    """Discount vs gradient under the paper's uniform box and under Gaussian curiosity."""
    r, q, delta, sigma = 1.0, 2.0, 0.5, 0.5
    slopes = [0.0, 0.5, 1.0, 2.0, 4.0, 8.0]
    out: dict = {
        "slopes": slopes,
        "uniform": [],
        "gaussian": [],
        "floor": 1 / np.sqrt(1 + (q / r) ** 2),
    }
    print("\nH. Discount vs |grad f| (per dimension, r=1, q=2): paper's uniform box vs Gaussian")
    header = f"{'|grad f|':>9} {'uniform box':>12} {'Gaussian':>10}"
    print(f"{header}   floor 1/sqrt(1+(q/r)^2) = {out['floor']:.4f}")
    for g in slopes:
        if g == 0:
            uniform = 1.0
        else:  # |sinh(nu g delta)/(nu g delta)| / (sinh(r g delta)/(r g delta)), exact
            a = (r + 1j * q) * g * delta
            uniform = abs(np.sinh(a) / a) / (np.sinh(r * g * delta) / (r * g * delta))
        gaussian = float(np.exp(-(q**2) * sigma**2 * g**2 / 2))
        out["uniform"].append(float(uniform))
        out["gaussian"].append(gaussian)
        print(f"{g:>9} {uniform:>12.4f} {gaussian:>10.2e}")
    plt = _plt()
    if plt:
        fig, ax = plt.subplots(figsize=(5, 3.2))
        ax.semilogy(slopes, out["uniform"], "o-", label="uniform box (paper, Theorem 3)")
        ax.semilogy(slopes, out["gaussian"], "s-", label="Gaussian curiosity (pybary)")
        ax.axhline(out["floor"], color="gray", ls="--", lw=1, label=r"floor $(1+q^2/r^2)^{-1/2}$")
        ax.set_ylim(1e-6, 2)
        ax.set_xlabel(r"$|\nabla f|$")
        ax.set_ylabel("relative expected weight")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(FIG_DIR / "complex_nu_theorem3.png", dpi=120)
    return out


# --------------------------------------------------------------------------- I
def ratio_rule_scale(seeds: int) -> dict:
    """The paper's guidance is the ratio Im/Re; the same ratio on a * f behaves differently."""
    d, c = 5, 2.0 * np.ones(5)

    def f(x):
        return float(np.sum((np.asarray(x) - c) ** 2))

    out: dict = {"a": [0.1, 1.0, 10.0, 100.0]}
    variants = {
        "real nu=1": dict(nu=1.0),
        "nu=1+2j": dict(nu=1 + 2j),
        "adapt_phase c=1": dict(nu=1 + 1j, adapt_phase=True),
    }
    print("\nI. Same ratio Im/Re = 2 on a*f (5-D sphere): median f(xhat) of the unscaled f")
    print(f"{'a':>6} " + " ".join(f"{k:>16}" for k in variants))
    for a in out["a"]:

        def g(x, a=a):
            return a * f(x)

        row = []
        for name, kw in variants.items():
            vals = [
                f(
                    minimize(
                        g,
                        np.random.default_rng(s).uniform(0.5, 3.5, d),
                        iterations=2500,
                        rng=s,
                        **kw,
                    ).x
                )
                for s in range(seeds)
            ]
            out.setdefault(name, []).append(float(np.median(vals)))
            row.append(np.median(vals))
        print(f"{a:>6} " + " ".join(f"{v:>16.3g}" for v in row))
    return out


# --------------------------------------------------------------------------- J
def evaluation_locations(seeds: int) -> dict:
    """Abstract: the variant should 'avoid evaluations at high-gradient points'."""

    def f(x):
        return float(np.sum((np.asarray(x) - 2.0) ** 2))

    out: dict = {}
    print("\nJ. Mean |grad f| at the test points (2-D parabola from (0.5, 0.5), 2000 evaluations)")
    for name, nu in (("real nu=1", 1.0), ("nu=1+2j", 1 + 2j)):
        means = []
        for s in range(seeds):
            opt = Barycenter([0.5, 0.5], nu=nu, rng=s)
            grads = []
            for _ in range(2000):
                xs = opt.ask(1)
                opt.tell(xs, [f(xs[0])])
                grads.append(2 * np.linalg.norm(xs[0] - 2.0))
            means.append(np.mean(grads))
        out[name] = float(np.mean(means))
        print(f"  {name:<10} {out[name]:.3f}")
    return out


# --------------------------------------------------------------------------- K
def partial_evaluation(seeds: int) -> dict:
    """Sec. 6: the complex version 'seems particularly appropriate' for partial evaluation."""
    out: dict = {}
    print("\nK. Partial evaluation, f = sum of 3 terms, one term per query: median |xhat - argmin|")
    variants = {
        "real nu=0.5": dict(nu=0.5),
        "nu=0.5+1j": dict(nu=0.5 + 1j),
        "adapt_phase": dict(nu=0.5 + 1j, adapt_phase=True, complex_estimator="real"),
    }
    print(f"{'terms':>14} " + " ".join(f"{k:>12}" for k in variants))
    for label, centers in (("homogeneous", [1.5, 2.0, 2.5]), ("heterogeneous", [0.0, 2.0, 4.0])):
        cs = np.array(centers)

        def term(x, j, cs=cs):
            return float((x[0] - cs[j]) ** 2)

        row = []
        for name, kw in variants.items():
            errs = [
                abs(
                    minimize(
                        PartialOracle(term, 3, rng=s),
                        [0.5],
                        iterations=3000,
                        lambda_=0.99,
                        rng=s,
                        **kw,
                    ).x[0]
                    - cs.mean()
                )
                for s in range(seeds)
            ]
            out.setdefault(label, {})[name] = float(np.median(errs))
            row.append(np.median(errs))
        print(f"{label:>14} " + " ".join(f"{v:>12.3f}" for v in row))
    return out


# --------------------------------------------------------------------------- L
def parallel_merge(repeats: int) -> dict:
    """Sec. 6: 'Parallelization is perhaps a compelling argument for the complex version'."""
    d, c = 5, 2.0 * np.ones(5)

    def f(x):
        return float(np.sum((np.asarray(x) - c) ** 2))

    out: dict = {}
    print("\nL. Merging 8 independent runs (5-D sphere, 1000 evaluations each)")
    print(f"{'':>16} {'single run':>11} {'merged':>9} {'gain':>6} {'merge errors':>13}")
    for name, kw in (
        ("real nu=1", dict(nu=1.0)),
        ("nu=1+2j", dict(nu=1 + 2j)),
        ("adapt_phase", dict(nu=1 + 1j, adapt_phase=True, complex_estimator="real")),
    ):
        merged, single, failures = [], [], 0
        for rep in range(repeats):
            parts = [
                minimize(
                    f,
                    np.random.default_rng(100 * rep + s).uniform(0.5, 3.5, d),
                    iterations=1000,
                    rng=100 * rep + s,
                    **kw,
                ).optimizer
                for s in range(8)
            ]
            single += [f(p.xhat) for p in parts]
            try:
                merged.append(f(Barycenter.merge_all(parts).xhat))
            except ValueError:
                failures += 1
        ms, mm = float(np.median(single)), float(np.median(merged))
        out[name] = {"single": ms, "merged": mm, "failures": failures}
        print(f"{name:>16} {ms:>11.4f} {mm:>9.4f} {ms / mm:>6.1f} {failures:>10}/{repeats}")
    return out


# --------------------------------------------------------------------------- M
def asymmetry_and_real_part(seeds: int) -> dict:
    """Sec. 6: 'higher values of nu' make the asymmetry bias smaller; complex not analysed."""

    def f(x):
        u = float(x[0]) - 2.0
        return 10 * u * u if u < 0 else 0.1 * u * u

    out: dict = {}
    print("\nM. Asymmetric valley: median |xhat - 2| for growing Re(nu), with and without Im(nu)")
    for name, nu in (
        ("nu=1", 1.0),
        ("nu=10", 10.0),
        ("nu=100", 100.0),
        ("nu=1+2j", 1 + 2j),
        ("nu=10+20j", 10 + 20j),
    ):
        errs = [
            abs(minimize(f, [0.5], iterations=2000, nu=nu, rng=s).x[0] - 2) for s in range(seeds)
        ]
        out[name] = float(np.median(errs))
        print(f"  {name:<10} {out[name]:.3f}")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    seeds = 5 if a.quick else 20
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    results = {
        "A_discount": discount_factor(),
        "B_coherence": coherence_vs_dimension(),
        "C_dimension": search_vs_dimension(max(3, seeds // 2)),
        "D_bias": bias_vs_q(seeds),
        "E_estimator": estimator_and_offset(seeds),
        "F_noise": noise_sensitivity(seeds),
        "G_guard": guard_effect(seeds),
        "H_theorem3_sampling": theorem3_sampling_model(),
        "I_ratio_rule": ratio_rule_scale(max(3, seeds // 2)),
        "J_evaluation_locations": evaluation_locations(max(3, seeds // 2)),
        "K_partial_evaluation": partial_evaluation(max(3, seeds // 2)),
        "L_parallel_merge": parallel_merge(max(3, seeds // 2)),
        "M_asymmetry": asymmetry_and_real_part(max(3, seeds // 2)),
    }
    out = ROOT / "benchmarks" / "results" / "complex_nu.json"
    out.write_text(json.dumps(results, indent=1, default=float))
    print(f"\nresults: {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
