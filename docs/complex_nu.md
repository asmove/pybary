# Analysis: the complex-ν variant

The barycenter method weights test points by \(e^{-\nu f(x_i)}\). With a complex exponent
\(\nu = r + iq\) (Pait, [arXiv:1801.10533](https://arxiv.org/abs/1801.10533), Theorem 3), the
weights also carry a phase \(e^{-iqf}\). Where \(f\) changes quickly, neighbouring test points
have very different phases and partially cancel ("destructive interference"). Near stationary
points the phases agree and the points add up. The estimate is the componentwise modulus of the
complex barycenter, \(\hat x = |\eta|\), where \(\eta = \sum_i x_i w_i / \sum_i w_i\).

This page quantifies that mechanism for Gaussian curiosity. It explains the variant's behaviour
in the benchmarks and ends with recommendations. Every number comes from
[`benchmarks/complex_nu_analysis.py`](https://github.com/asmove/pybary/blob/main/benchmarks/complex_nu_analysis.py)
(about 1 minute; raw results in `benchmarks/results/complex_nu.json`).

## Summary

| Question | Finding |
|---|---|
| How strong is the discount? | Exactly \(e^{-q^2\sigma^2\lvert\nabla f\rvert^2/2}\) relative to real \(\nu\), for Gaussian curiosity of scale \(\sigma\). |
| Why does it fail in high dimension? | Near a minimum the phase coherence decays as \((1 + 4q^2\sigma^4/(1+2r\sigma^2)^2)^{-d/4}\), exponentially in \(d\). Scaling \(q \propto 1/\sqrt d\) keeps it constant and fixes the 30-D failures. |
| Which bias does it remove? | The drag of early, high-gradient test points (2-D parabola: error 0.12 to 0.027). It does **not** remove the bias toward the flatter side of an asymmetric minimum, because it favours low-gradient regions. |
| Does the modulus matter? | Little. \(\operatorname{Re}\eta\) performs the same away from the origin and needs no \(x \ge 0\). |
| Noise? | Better than real \(\nu\) while \(q\,\sigma_{\text{noise}} \lesssim 1\); no advantage beyond that. |
| Guard (#106)? | `cancel_tol=0.5` removes the runs that end far away (up to 6/20 without it) and improves the median. |

## 1. How much are high-gradient points discounted?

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

## 2. Why the variant fails in high dimension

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
of section 7 (`adapt_phase`) does at least as well without knowing the dimension. A fixed \(q=2\) is
even better up to 10-D: more discounting helps until the coherence collapses. The best target
coherence is therefore below the 0.8 used here; this is a tuning question for an adaptive rule
([#118](https://github.com/asmove/pybary/issues/118)).

More generally, the relevant quantity is the phase spread \(q \cdot \operatorname{sd}(f)\) over
the test points, of which \(\sqrt d\) is the sphere's special case. A rule of thumb that does not
depend on the problem is to choose \(q\) so that \(q \cdot \operatorname{sd}(f) \approx 1\) near
the optimum.

## 3. Which bias does it remove?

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

## 4. Does the modulus estimator matter?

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

## 5. Measurement noise

Additive noise of standard deviation \(\sigma_n\) multiplies every expected weight by
\(e^{-q^2\sigma_n^2/2}\), the same Gaussian identity as in section 1. It destroys coherence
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

## 6. The cancellation guard

Runs that end far from the minimizer (2-D parabola, 20 seeds), and the median error:

| \(\nu\) | `cancel_tol=1e-6` | `cancel_tol=0.5` (default) |
|---|---|---|
| 1 + 2i | 0/20, 0.027 | 0/20, 0.027 |
| 1 + 5i | 4/20, 0.021 | **0/20, 0.018** |
| 1 + 10i | 6/20, 0.031 | **0/20, 0.016** |

The guard costs nothing when the phases are coherent and removes the failures when they are
not. It treats the symptom of low coherence (section 2), whereas scaling \(q\) removes the cause.

## 7. Implemented remedies

Two options follow from sections 2 and 4.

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

## Recommendations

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
