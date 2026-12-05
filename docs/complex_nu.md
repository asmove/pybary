# Critical review: the complex-ν variant

The original article (Pait, [arXiv:1801.10533](https://arxiv.org/abs/1801.10533), Sections 4–6)
introduces a complex weight exponent \(\nu = r + iq\). The barycenter
\(\eta = \sum_i x_i e^{-\nu f(x_i)} / \sum_i e^{-\nu f(x_i)}\) then carries a phase, and test points
where \(f\) changes quickly should partially cancel ("destructive interference", after Feynman
and the stationary-phase approximation). The estimate is the componentwise modulus
\(\hat x = \lvert\eta\rvert\). The 2021 overview ([arXiv:2102.10467](https://arxiv.org/abs/2102.10467))
notes that the variant has yet to be tested more fully, and reports no experiments with it.

This page lists the article's statements and hypotheses about the variant, tests each one by
derivation or experiment, and draws conclusions from the extensions implemented in pybary.
Experiments are reproducible with
[`benchmarks/complex_nu_analysis.py`](https://github.com/asmove/pybary/blob/main/benchmarks/complex_nu_analysis.py)
(about 2 minutes; raw numbers in `benchmarks/results/complex_nu.json`). Evidence sections E1–E12
are below the verdicts.

## Claims and verdicts

| # | Statement in the article | Where | Verdict | Evidence |
|---|---|---|---|---|
| 1 | The complex version avoids evaluations at high-gradient points. | Abstract | **Overstated.** It lowers the *weight* of such points; it does not avoid evaluating them. The mean gradient at the test points falls by only 6%. | E9 |
| 2 | It puts less weight on queries where \(f\) changes fast. | Sec. 1, 4 | **Confirmed**, and with Gaussian curiosity much stronger than the article shows: factor \(e^{-q^2\sigma^2\lvert\nabla f\rvert^2/2}\). | E1, E8 |
| 3 | Theorem 3: contributions away from \(\nabla f \approx 0\) are discounted by a factor that grows with the gradient. | Sec. 4 | **Not supported by its own derivation.** Under the assumed uniform sampling in a box, the discount *saturates* at \((1+q^2/r^2)^{-1/2}\) per dimension, independent of \(\lvert\nabla f\rvert\). The derivation also needs box sizes tuned so that \(\operatorname{Im}[\nu f'\delta] = k\pi\), and no proof is given. The gradient dependence holds for Gaussian curiosity. | E8 |
| 4 | Points near critical points (\(\nabla f \approx 0\)) keep their weight (implicit in Theorem 3). | Sec. 4 | **Refuted in high dimension.** At the minimum itself, curvature destroys phase coherence as \((1 + 4q^2\sigma^4/(1+2r\sigma^2)^2)^{-d/4}\). With a fixed \(q\), every 30-D run failed. | E2 |
| 5 | Choose \(\operatorname{Im}\nu\) larger than \(\operatorname{Re}\nu\), but not so large that noise causes problems. | Sec. 4 | **Incomplete.** The ratio is scale-free, but the behaviour is not: the same ratio is the best option for \(f\) and the worst for \(10f\). The quantity that governs discount, coherence and noise is \(q \cdot \operatorname{sd}(f)\), and it must also shrink with dimension. | E2, E5, E10 |
| 6 | The estimate is the modulus \(\lvert\eta\rvert\), which requires \(x_i \ge 0\). | Eq. 9, Sec. 4 | **Not necessary.** \(\operatorname{Re}\eta\) performs the same away from the origin, is translation-equivariant, and needs no sign constraint. The requirement comes from the estimator, not from the method. | E4 |
| 7 | In recursive use, the partial-sum property (Eq. 10) loses applicability, and the phase information is lost when taking the modulus. | Sec. 4 | **Partly.** The partial-sum identity holds *exactly* in recursion: merging equals the batch over the union, in any order. What breaks is the uniform-sampling assumption, which the Gaussian analysis replaces. The benefit is in the weights, not in the modulus: \(\operatorname{Re}\eta\) does as well. | E4, E11 |
| 8 | Noise errors are of first order in the noise variance (Theorem 4); a large imaginary part makes the complex version sensitive to noise. | Sec. 4–5 | **Confirmed and quantified.** For complex \(\nu\) the effect is not of first order: noise multiplies every weight by \(e^{-q^2\sigma_n^2/2}\), and the advantage disappears near \(q\,\sigma_n \approx 1\). | E5 |
| 9 | The complex version seems particularly appropriate for partial evaluation (one term of \(f = \sum f_k\) per query). | Sec. 6 | **Not supported.** No advantage with homogeneous terms (0.051 real vs 0.053 complex) and no rescue with heterogeneous terms (both fail, about 1.9). The phase is stationary at the critical points of *each term*, not of the sum. | E3, E10 |
| 10 | An occasional small value of the goal function could mislead the search. | Sec. 6 | **Confirmed** (heterogeneous partial evaluation, real and complex). | E10 |
| 11 | Parallelization is perhaps a compelling argument for the complex version. | Sec. 6 | **Not specific to it.** Combining partial barycenters (Eq. 17) works equally with real \(\nu\): 8 merged runs improve by 8.8× (real) vs 7.6–8.3× (complex). Complex merges did not cancel in practice. | E11 |
| 12 | Higher values of \(\nu\) make the bias from asymmetry smaller; the complex case is not analysed. | Sec. 6 | **Confirmed for \(\operatorname{Re}\nu\)** (0.53 → 0.40 → 0.16 for \(\nu = 1, 10, 100\)). The imaginary part hurts at \(\operatorname{Re}\nu = 1\) (0.62) and helps a little at \(\operatorname{Re}\nu = 10\) (0.32 vs 0.40). | E3, E12 |
| 13 | No convergence analysis is given. | Sec. 3 | **Added finding:** the complex recursion is numerically sensitive. Rounding differences of \(10^{-16}\) grow to \(10^{-8}\) in about 90 steps, and near-cancellations throw the estimate far away. A guard is needed before any convergence statement. | E6 |

## Conclusions from the extensions

1. **The mechanism is real, but it depends on the sampling.** The article's own model (uniform
   box) only allows a bounded discount of at most \((1+q^2/r^2)^{-1/2}\) per dimension. With the
   Gaussian curiosity the algorithm actually uses, the discount is
   \(e^{-q^2\sigma^2\lvert\nabla f\rvert^2/2}\): strong and truly gradient-dependent. The variant
   works for a better reason than the one Theorem 3 gives.
2. **The design variable is the phase spread, not the ratio \(\operatorname{Im}\nu/\operatorname{Re}\nu\).**
   Discount (E1), coherence at the minimum (E2) and noise sensitivity (E5) all depend on products
   of \(q\) with the spread of \(f\) over the test points. A rule based on the ratio cannot be
   right across scales or dimensions. `adapt_phase=True` sets \(q = c/\operatorname{sd}_w(f)\) and
   removes the collapse in high dimension (sphere 30-D: 8.04 → 0.045 in the benchmarks).
3. **The modulus and the sign constraint are optional.** \(\operatorname{Re}\eta\)
   (`complex_estimator="real"`) gives the same results on any domain.
4. **Its niche is narrower than the article suggests.** The variant reduces the drag of early
   high-gradient points (2-D parabola: 0.12 → 0.027). It does not help partial evaluation or
   asymmetric minima at moderate \(\operatorname{Re}\nu\), and parallelization does not favour it.
   It needs \(q\,\sigma_n \lesssim 1\) under noise.
5. **Open questions:** convergence of the complex recursion with the guard, a theory for the
   adaptive phase rule, and the interaction of the imaginary part with large \(\operatorname{Re}\nu\)
   on asymmetric minima (claim 12).

## Evidence

### E1. How much are high-gradient points discounted?

Take a test point \(x + z\) with \(z \sim \mathcal N(0, \sigma^2 I)\) and a locally linear \(f\)
with gradient \(g\). The moment-generating function of the Gaussian gives

\[
\mathbb E\, e^{-\nu\, g^\top z} = e^{\nu^2 \sigma^2 \lvert g\rvert^2/2}
= e^{(r^2-q^2)\sigma^2\lvert g\rvert^2/2}\; e^{\,i r q \sigma^2 \lvert g\rvert^2},
\]

so, relative to the real exponent \(r\),

\[
\frac{\lvert\mathbb E\, e^{-(r+iq) g^\top z}\rvert}{\mathbb E\, e^{-r g^\top z}}
= e^{-q^2 \sigma^2 \lvert g\rvert^2 / 2}.
\]

This is a quantitative form of Theorem 3. The discount depends on the product
\(q\,\sigma\,\lvert\nabla f\rvert\), the phase change across one curiosity step, and not on
\(q\) alone. The Monte Carlo check (\(r=1, q=2, \sigma=0.5\), 200 000 samples) matches it to
three decimals:

![Discount factor](images/complex_nu_discount.png)

### E2. Why the variant fails in high dimension

At a minimum the gradient vanishes, and the spread of \(f\) over the test points comes from the
curvature. For the sphere \(f = \lvert z\rvert^2\) the Gaussian integral gives
\(\mathbb E\, e^{-\nu \lvert z\rvert^2} = (1 + 2\nu\sigma^2)^{-d/2}\). The **phase coherence**,
the fraction of the weight that survives cancellation, is

\[
C_d = \frac{\lvert \mathbb E\, w\rvert}{\mathbb E\,\lvert w\rvert}
= \left(1 + \frac{4 q^2 \sigma^4}{(1+2r\sigma^2)^2}\right)^{-d/4}.
\]

The value of \(f\) at a test point sums \(d\) squared coordinates, so its spread grows like
\(\sqrt d\). With a fixed \(q\) the phases become effectively random and the coherence decays
**exponentially with the dimension**. With \(r = 1, q = 2, \sigma = 0.5\) it falls from 0.83 in
2-D to 0.06 in 30-D and 0.01 in 50-D. The complex barycenter \(\eta\) then divides by a nearly
cancelled sum and is dominated by noise. This is the mechanism behind the 30-D benchmark results
and behind the occasional far-away runs that the cancellation guard (#106) now rejects.

Choosing \(q \propto 1/\sqrt d\), such that \(4q^2\sigma^4/(1+2r\sigma^2)^2 = \kappa/d\), gives
\(C_d \to e^{-\kappa/4}\), independent of the dimension:

![Coherence vs dimension](images/complex_nu_coherence.png)

The searches confirm it. On the sphere centred at \(2\cdot\mathbf 1\) (inside \(x \ge 0\)), with
a budget of \(500d\) and 10 seeds:

| dim | real \(\nu=1\) | \(\nu = 1+2i\) | \(q \propto 1/\sqrt d\) (equal to 2 in 2-D) | `adapt_phase`, \(c = 1\) |
|---|---|---|---|---|
| 2 | 0.0079 | 0.0014 | 0.0014 | **0.00043** |
| 5 | 0.026 | **0.0038** | 0.0080 | 0.0054 |
| 10 | 0.028 | **0.010** | 0.016 | 0.014 |
| 20 | 0.040 | 1.97 (5/10 runs fail) | 0.029 | **0.022** |
| 30 | 0.058 | 15 (10/10 fail) | 0.047 | **0.040** (1/10 fails) |

![Search vs dimension](images/complex_nu_dimension.png)

With the scaling, the complex variant beats real \(\nu\) in every dimension. The adaptive rule
of E7 (`adapt_phase`) does at least as well without knowing the dimension. A fixed \(q=2\) is
even better up to 10-D: more discounting helps until the coherence collapses. The best target
coherence is therefore below the 0.8 used here; this is a tuning question for an adaptive rule
([#118](https://github.com/asmove/pybary/issues/118)).

More generally, the relevant quantity is the phase spread \(q \cdot \operatorname{sd}(f)\) over
the test points, of which \(\sqrt d\) is the sphere's special case. A rule of thumb that does not
depend on the problem is to choose \(q\) so that \(q \cdot \operatorname{sd}(f) \approx 1\) near
the optimum.

### E3. Which bias does it remove?

The real barycenter is biased in two ways. It is **dragged by history**: early test points, far
from the minimum, keep their weight. It is also **pulled toward the flatter side** of an
asymmetric minimum. The complex variant acts on the first and not on the second.

- **2-D parabola** (symmetric; minimizer (2, 2), start (0.5, 0.5), 20 seeds): median error 0.12
  with real \(\nu = 1\) and 0.027 with \(\nu = 1 + 2i\). The early points sit where the gradient is
  large, and the phase discounts them.
- **Asymmetric 1-D valley** (\(10u^2\) on the left, \(0.1u^2\) on the right of the minimizer): the
  median error stays between 0.53 and 0.65 for every \(q\) from 0 to 10 (0.58 with real
  \(\nu\)). The discount favours low-gradient
  regions, and the flat side *is* the low-gradient region, so the variant cannot correct this
  bias. Use `x_best`, a growing `nu` schedule or `adapt_sigma` instead.

The same mechanism explains an earlier finding on [partial evaluation](guide.md). When each
query evaluates a single term \(f_j\), the phase is stationary at the stationary points *of that
term*, so the complex variant locks onto the minimizers of individual terms instead of their sum.

### E4. Does the modulus estimator matter?

The paper's estimate \(\hat x = \lvert\eta\rvert\) requires nonnegative coordinates; the
benchmarks had to shift the variables by +5. An alternative is \(\operatorname{Re}\eta\): a real
weighted average with weights \(\operatorname{Re}(w_i/\sum_j w_j)\), some of them negative, that
sum to 1. It is translation-equivariant and needs no sign constraint. With the minimizer at
\(c\cdot\mathbf 1\) in 2-D, \(\nu = 1+2i\) and 20 seeds (median distance to the minimizer):

| c | \(\lvert\eta\rvert\) | \(\operatorname{Re}\eta\) | real \(\nu = 1\) |
|---|---|---|---|
| 0.3 | **0.025** | 0.032 | 0.077 |
| 1 | **0.025** | 0.029 | 0.097 |
| 3 | 0.030 | 0.031 | 0.097 |
| 10 | 0.031 | 0.031 | 0.097 |
| 100 | 0.031 | 0.031 | 0.097 |

Far from the origin the two estimators coincide, as expected: \(\lvert c + \delta\rvert \approx
c + \operatorname{Re}\delta\) for small complex \(\delta\). Near the origin the modulus is slightly
better. \(\operatorname{Re}\eta\) would let the variant run on any domain without shifting
coordinates, at a small cost close to the origin.

### E5. Measurement noise

Additive noise of standard deviation \(\sigma_n\) multiplies every expected weight by
\(e^{-q^2\sigma_n^2/2}\), the same Gaussian identity as in E1. It destroys coherence
uniformly, everywhere. On the 2-D parabola (20 seeds, median distance):

| noise sd | real \(\nu=1\) | \(\nu = 1+2i\) |
|---|---|---|
| 0 | 0.12 | **0.027** |
| 0.1 | 0.13 | **0.030** |
| 0.3 | 0.14 | **0.044** |
| 1.0 | **0.17** | 0.18 |

The complex variant keeps its advantage while \(q\,\sigma_n \lesssim 1\) (here
\(\sigma_n \lesssim 0.5\)) and loses it beyond. This matches the paper's warning that large noise
makes it unreliable.

### E6. The cancellation guard and numerical sensitivity

The complex recursion is sensitive to rounding (#106). Running the same seed with numpy 1.22 and
2.x, whose random streams are identical, the trajectories differ by \(10^{-16}\) after 2 steps,
\(10^{-8}\) after about 90, and \(0.1\) after about 140. In the failing runs this happens when the
phase coherence \(\lvert\sum w\rvert/\sum\lvert w\rvert\) drops to about 0.006: \(\eta\) then divides
by a nearly cancelled sum and the estimate jumps (up to 27 units in one step). Without a guard,
about 1 run in 5 with \(\nu = 1 + 5i\) ended far from the minimizer.

Runs that end far from the minimizer (2-D parabola, 20 seeds), and the median error:

| \(\nu\) | `cancel_tol=1e-6` | `cancel_tol=0.5` (default) |
|---|---|---|
| 1 + 2i | 0/20, 0.027 | 0/20, 0.027 |
| 1 + 5i | 4/20, 0.021 | **0/20, 0.018** |
| 1 + 10i | 6/20, 0.031 | **0/20, 0.016** |

The guard costs nothing when the phases are coherent and removes the failures when they are
not. It treats the symptom of low coherence (E2), whereas scaling \(q\) removes the cause.

### E7. Remedies implemented in pybary

Two options follow from E2 and E4.

**`adapt_phase=True`** ([#118](https://github.com/asmove/pybary/issues/118)) reinterprets
\(\operatorname{Im}\nu\) as a dimensionless target \(c\). At each evaluation it uses
\(q = c / \operatorname{sd}_w(f)\), where \(\operatorname{sd}_w(f)\) is the standard deviation of
the objective values weighted by \(\lvert w\rvert\), updated recursively. Weighting matters: a
plain running standard deviation is dominated by test points on steep walls (on Rosenbrock it
drove \(q\) to almost zero and the search fell back to real \(\nu\)). The weighted spread
measures the points that actually carry weight. \(c = 1\) was the most robust target among
\(c \in \{0.5, 1, 2, 3\}\).

**`complex_estimator="real"`** ([#119](https://github.com/asmove/pybary/issues/119)) uses
\(\hat x = \operatorname{Re}\eta\): no sign constraint and no shift of the variables.

Benchmark suite (median of 5 seeds; recommendation \(f(\hat x)\)): the earlier configuration,
\(\nu = 1 + 2i\) with \(\lvert\eta\rvert\) on variables shifted by +5, against
`nu=1+1j, adapt_phase=True, complex_estimator="real"`:

| case | real \(\nu = 1\) | before | after | CMA-ES |
|---|---|---|---|---|
| sphere 30-D | 0.059 | 8.04 | **0.045** | 1.5e-14 |
| sphere 30-D, noisy | 0.060 | 8.74 | **0.035** | 0.10 |
| Rastrigin 2-D | 6.13 | 23.2 | **1.94** | 1.0 |
| Ackley 2-D | 0.086 | 0.148 | **0.040** | 1.3e-11 |
| Rosenbrock 2-D | 1.09 | **0.245** | 0.346 | 3.3e-17 |
| Rastrigin 2-D, noisy | 13.1 | **5.63** | 8.1 | 1.0 |

The collapses in high dimension are gone. The few losses are moderate, and the variant now runs
on any domain. Full tables are in [Benchmarks](benchmarks.md).


### E8. Theorem 3 under the article's sampling model

Theorem 3 averages \(e^{-\nu f}\) over a box \(\lvert y^\alpha\rvert \le \delta\) with uniform
sampling and a linear \(f\). In one dimension the average is
\(\sinh(\nu f'\delta)/(\nu f'\delta)\). Divided by the real case, its modulus is

\[
D_{\text{box}} = \left\lvert\frac{\sinh(\nu f'\delta)}{\nu f'\delta}\right\rvert
\Big/ \frac{\sinh(r f'\delta)}{r f'\delta}
\;\xrightarrow{\;\lvert f'\rvert\to\infty\;}\; \frac{1}{\sqrt{1 + q^2/r^2}},
\]

a floor that does not depend on the gradient. The article's condition
\(\operatorname{Im}[\nu f'\delta] = k\pi\) selects box sizes where \(\sin q = 0\), and there the
value is exactly that floor. So in the article's own model, high-gradient regions are discounted
by a bounded factor set by \(\operatorname{Im}\nu/\operatorname{Re}\nu\), not by an amount that grows
with \(\lvert\nabla f\rvert\). Under the Gaussian curiosity of E1 the discount keeps falling
(\(r = 1, q = 2, \delta = \sigma = 0.5\)):

| \(\lvert\nabla f\rvert\) | 0.5 | 1 | 2 | 4 | 8 |
|---|---|---|---|---|---|
| uniform box (article) | 0.96 | 0.85 | 0.57 | 0.46 | 0.45 |
| Gaussian (pybary) | 0.88 | 0.61 | 0.14 | 3.4e-4 | 1.3e-14 |

![Theorem 3 sampling model](images/complex_nu_theorem3.png)

### E9. Does the variant avoid evaluations at high-gradient points?

The test points are drawn around the current estimate, whatever the weights. On the 2-D parabola
(from (0.5, 0.5), 2000 evaluations, 10 seeds), the mean \(\lvert\nabla f\rvert\) at the test points
is 1.37 with real \(\nu\) and 1.29 with \(\nu = 1+2i\). The reduction is indirect: the estimate
moves away from steep regions sooner. The weights change much more than the evaluation
locations do.

### E10. The ratio rule across scales and partial evaluation

The same \(\nu = 1 + 2i\) (ratio 2) on \(a \cdot f\), for the 5-D sphere (median \(f(\hat x)\),
10 seeds):

| \(a\) | real \(\nu = 1\) | \(\nu = 1 + 2i\) | `adapt_phase`, \(c = 1\) |
|---|---|---|---|
| 0.1 | 2.72 | 2.28 | **0.37** |
| 1 | 0.026 | **0.0038** | 0.0054 |
| 10 | **0.0011** | 0.015 | 0.0019 |
| 100 | **0.021** | 0.024 | **0.021** |

The ratio is identical in every row, yet the complex version is the best option for \(a = 1\)
and the worst for \(a = 10\). Rescaling \(f\) rescales \(q\cdot\operatorname{sd}(f)\), which is what
matters. `adapt_phase` follows the scale of the phase; the real part still depends on scale,
which `normalize=True` addresses.

Partial evaluation (\(f = \sum_{k=1}^{3} f_k\), one random term per query, \(\lambda = 0.99\);
median distance to the minimizer of the sum):

| terms | real \(\nu = 0.5\) | \(\nu = 0.5 + i\) | `adapt_phase` |
|---|---|---|---|
| homogeneous (centres 1.5, 2, 2.5) | **0.051** | 0.053 | 0.054 |
| heterogeneous (centres 0, 2, 4) | 1.90 | 1.84 | 1.99 |

### E11. Parallel searches

Eight independent runs (5-D sphere, 1000 evaluations each) merged with Eq. 17
(`Barycenter.merge_all`), 10 repetitions:

| | single run | merged | gain | merges that cancelled |
|---|---|---|---|---|
| real \(\nu = 1\) | 0.040 | 0.0045 | 8.8× | 0/10 |
| \(\nu = 1 + 2i\) | 0.0089 | 0.0012 | 7.6× | 0/10 |
| `adapt_phase` | 0.010 | 0.0012 | 8.3× | 0/10 |

Merging helps every version by a similar factor, so parallelization is not an argument for the
complex one in particular. Merging is exact in any order (tested), contrary to the article's
caution about recursive use.

### E12. Asymmetric minimum and the size of \(\nu\)

Valley with \(10u^2\) on the left and \(0.1u^2\) on the right of the minimizer (median
\(\lvert\hat x - 2\rvert\), 10 seeds): \(\nu = 1\): 0.53; \(\nu = 10\): 0.40; \(\nu = 100\): 0.16;
\(\nu = 1 + 2i\): 0.62; \(\nu = 10 + 20i\): 0.32.

## Practical recommendations

1. **Scale the imaginary part with the problem**, or let `adapt_phase=True` do it. Keep
   \(q\,\sigma\,\lvert\nabla f\rvert\) and \(q \cdot \operatorname{sd}(f)\) of order 1; for the
   sphere this means \(q \propto 1/\sqrt d\). With `adapt_phase`, start from `nu = 1 + 1j`.
2. **Use it for drag, not for asymmetry.** The variant helps when early, high-gradient points
   bias the real barycenter. It does not help with asymmetric minima or heterogeneous partial
   evaluation.
3. **Keep \(q\,\sigma_{\text{noise}} \lesssim 1\)** with noisy oracles.
4. **Use `complex_estimator="real"`** unless the coordinates are naturally nonnegative and close
   to the origin, where the paper's modulus is slightly better.
5. **Keep the guard** (`cancel_tol=0.5`).
