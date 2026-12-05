# Theory: convergence for real ν

The article (Pait, [arXiv:1801.10533](https://arxiv.org/abs/1801.10533), Sec. 3) says that a
convergence analysis could be attempted but does not carry it out. This page gives a theoretical
analysis of the recursive method with **real** \(\nu\). Each statement says whether it is a
rigorous result (with proof or a proof sketch that relies on standard lemmas) or a heuristic.
Numerical verification is left for later.

## Setting and notation

Fixed \(\nu > 0\), \(\sigma > 0\), no momentum (\(\zeta = 0\)), no forgetting (\(\lambda = 1\)) unless
stated otherwise, and no projection. The first test point is \(x_1 = x_0\), and then

\[
x_n = \hat x_{n-1} + z_n,\quad z_n \overset{\text{iid}}{\sim} \mathcal N(0, \sigma^2 I_d),\qquad
w_n = e^{-\nu f(x_n)},\quad m_n = m_{n-1} + w_n,\quad
\hat x_n = \hat x_{n-1} + r_n z_n,\ \ r_n = \frac{w_n}{m_n},
\]

with \(m_1 = w_1\), \(\hat x_1 = x_0\). \(\mathcal F_n\) is the history up to step \(n\).

**Assumption A1.** \(f\) is measurable and bounded below, \(f \ge f_{\min}\). Let \(W = e^{-\nu f_{\min}}\),
so \(0 < w_n \le W\).

The central object is the **Gaussian-smoothed Boltzmann factor**

\[
F(x) = F_{\nu,\sigma}(x) = \mathbb E\!\left[e^{-\nu f(x+z)}\right]
= \left(e^{-\nu f} * \varphi_\sigma\right)(x), \qquad z \sim \mathcal N(0,\sigma^2 I).
\]

Under A1, \(F\) is \(C^\infty\) with \(0 < F \le W\), \(\lvert\nabla F\rvert \le W\sqrt d/\sigma\), and
\(\nabla F\) is Lipschitz with constant \(L = W(d+1)/\sigma^2\). All three follow by differentiating
the Gaussian density under the integral, as in the proof of Lemma 1. **No smoothness of \(f\) is
needed.**

## Summary

| Result | Status | Consequence |
|---|---|---|
| L1. The expected step is \(\sigma^2\nabla F / m\) | Rigorous, any measurable \(f\) | The method is stochastic gradient **ascent on \(F\)**; Theorem 1 of the article without differentiability. |
| L2. \(\sum r_n^2 \le W/m_1\) and \(\sum_{k\le n} r_k \le \log(m_n/m_1)\) | Rigorous, deterministic | Steps are square-summable automatically; total step length grows only logarithmically. |
| P1. Travel budget \(\lvert\hat x_n - x_0\rvert \lesssim \sigma\sqrt d \log n\) | Rigorous (a.s., for large \(n\)) | Reaching distance \(D\) takes \(\exp(D/(\sigma\sqrt d))\) evaluations: slow with fixed \(\sigma\). |
| P2. \(\nabla F(\hat x_n) \to 0\) a.s. | Rigorous under A1 + A2 (sketch with standard lemmas) | Convergence to critical points of \(F\). |
| P3. Limits are maxima of \(F\), not minima of \(f\) | Rigorous for the characterization; avoidance of non-maxima follows standard results | The estimate targets the mode of the blurred Boltzmann density. |
| P4. Bias law \(-\frac{f'''}{2f''}\,\frac{\sigma^2}{1+\nu f''\sigma^2}\) | Exact for quadratics; first-order perturbation otherwise | Bias toward the flat side, vanishing as \(\sigma^2\) or \(1/\nu\). |
| P5. \(\lambda < 1\): constant gain, no pointwise convergence, tracking trade-off | Heuristic (standard constant-step stochastic approximation) | Explains forgetting and the choice of \(\lambda\). |

## L1. Exact drift

**Lemma 1.** Under A1, for every \(n \ge 2\),
\(\;\mathbb E[w_n z_n \mid \mathcal F_{n-1}] = \sigma^2 \nabla F(\hat x_{n-1})\).

*Proof.* With \(x = \hat x_{n-1}\) fixed (it is \(\mathcal F_{n-1}\)-measurable and \(z_n\) is independent),
\(F(x) = \int e^{-\nu f(y)}\varphi_\sigma(y - x)\,dy\). Since \(\nabla_x \varphi_\sigma(y-x) =
\varphi_\sigma(y-x)(y-x)/\sigma^2\) and \(e^{-\nu f} \le W\), dominated convergence gives
\(\nabla F(x) = \sigma^{-2}\int e^{-\nu f(y)}(y-x)\varphi_\sigma(y-x)\,dy = \sigma^{-2}\mathbb E[w_n z_n]\). \(\square\)

If \(f\) is differentiable, Stein's identity rewrites this as
\(\nabla \log F(x) = -\nu\,\mathbb E_q[\nabla f]\), where \(q \propto w\,\varphi_\sigma\) is the tilted test
distribution. This is the article's Theorem 1 ("the expected step is proportional to the average
gradient"). Lemma 1 shows that the statement needs no derivative of \(f\), which covers
non-smooth objectives such as the canoe function. It also shows *which* function is being ascended:
\(F\), and therefore \(\log F\).

## L2. Self-normalized steps

**Lemma 2.** Under A1, deterministically,
\[
\sum_{n\ge 2} r_n^2 \le \frac{W}{m_1},
\qquad
\sum_{k=2}^{n} r_k \le \log\frac{m_n}{m_1} \le \log\!\left(1 + \frac{(n-1)W}{m_1}\right).
\]

*Proof.* \(r_n^2 = w_n^2/m_n^2 \le W\,w_n/(m_n m_{n-1}) = W\,(1/m_{n-1} - 1/m_n)\), which
telescopes. For the second bound, \(r_k \le -\log(1 - r_k) = \log(m_k/m_{k-1})\), which also
telescopes, and \(m_n \le m_1 + (n-1)W\). \(\square\)

The step sizes \(r_n\) are random, but the recursion makes them square-summable on its own, which is
the usual condition for noise to average out in stochastic approximation. Their sum, the total
"step length" available to the search, grows only like \(\log n\).

## P1. Logarithmic travel budget

**Proposition 1.** Under A1, almost surely, for all \(n\) large enough,
\[
\lvert \hat x_n - x_0 \rvert \;\le\; \sigma\left(\sqrt d + 2\sqrt{\log n}\right)\,
\log\!\left(1 + \frac{(n-1)W}{w_1}\right).
\]

*Proof.* \(\lvert\hat x_n - x_0\rvert \le \sum_{k=2}^n r_k\lvert z_k\rvert \le \max_{k\le n}\lvert z_k\rvert\,
\sum_k r_k\). Gaussian concentration gives \(P(\lvert z_k\rvert \ge \sigma(\sqrt d + t)) \le e^{-t^2/2}\).
With \(t = 2\sqrt{\log k}\) the bound fails with probability at most \(k^{-2}\), which is summable, so
by Borel–Cantelli \(\max_{k\le n}\lvert z_k\rvert \le \sigma(\sqrt d + 2\sqrt{\log n})\) for all large \(n\).
Combine with Lemma 2. \(\square\)

**Consequence.** To move a distance \(D\) from the start, the method needs roughly
\(n \gtrsim (w_1/W)\, \exp\!\big(D / (\sigma\sqrt d)\big)\) evaluations: exponential in the distance
measured in units of the curiosity. A good start (\(w_1 \approx W\)) makes the budget *smaller*,
because one heavy early weight keeps \(m_n\) large. This is the "lucky point freezes the search"
effect. Consequences for the extensions:

- a fixed \(\sigma\) can only travel far very slowly, which explains the poor fixed-\(\sigma\) results on
  Rosenbrock 30-D;
- growing \(\sigma\) when progress is steady (`adapt_sigma`) and decaying it near the end enlarge the
  budget where it is needed;
- restarts reset \(m\) and with it the budget, which is why restarting from the best point helps on
  long curved valleys;
- \(\lambda < 1\) keeps \(m\) bounded, so steps never vanish (P5).

## P2. Almost-sure convergence of the gradient of F

**Assumption A2.** \(\sum_n m_n^{-2} < \infty\) almost surely ("no freezing"). It holds, for
example, if \(f\) is bounded above (then \(m_n \ge n\,e^{-\nu f_{\max}}\)), or if \((\hat x_n)\) stays
bounded and \(f\) is locally bounded. In the latter case each test point lands, with probability
bounded below, in a ball where \(f\) is bounded, and the conditional Borel–Cantelli lemma gives
linear growth of \(m_n\).

**Proposition 2.** Under A1 and A2, \(F(\hat x_n)\) converges almost surely,
\(\sum_n m_{n-1}^{-1}\lvert\nabla F(\hat x_{n-1})\rvert^2 < \infty\), and
\(\nabla F(\hat x_n) \to 0\) almost surely.

*Proof sketch.* Let \(\gamma_n = 1/m_{n-1}\), which is \(\mathcal F_{n-1}\)-measurable, and
\(\Delta_n = \hat x_n - \hat x_{n-1} = w_n z_n/(m_{n-1} + w_n)\). Writing
\(\frac{1}{m_{n-1}+w_n} = \gamma_n - \frac{\gamma_n w_n}{m_{n-1}+w_n}\) and using Lemma 1:

\[
\mathbb E[\Delta_n\mid\mathcal F_{n-1}] = \gamma_n\sigma^2\nabla F(\hat x_{n-1}) + e_n,
\quad \lvert e_n\rvert \le \gamma_n^2 W^2\sigma\sqrt d,
\qquad
\mathbb E[\lvert\Delta_n\rvert^2\mid\mathcal F_{n-1}] \le \gamma_n^2 W^2 d\sigma^2 .
\]

The descent lemma for the \(L\)-smooth \(F\) and \(\lvert\nabla F\rvert \le W\sqrt d/\sigma\) give
\[
\mathbb E[F(\hat x_n)\mid\mathcal F_{n-1}] \ge F(\hat x_{n-1}) + \sigma^2\gamma_n\lvert\nabla F(\hat x_{n-1})\rvert^2 - C\gamma_n^2,
\qquad C = W^3 d\left(1 + \tfrac{d+1}{2}\right).
\]

Apply the Robbins–Siegmund lemma to \(V_n = W - F(\hat x_n) \ge 0\), with \(\sum\gamma_n^2 < \infty\) by
A2. Then \(V_n\) converges and \(\sum\gamma_n\lvert\nabla F\rvert^2 < \infty\) a.s. Since
\(m_{n-1} \le (n-1)W\), \(\sum\gamma_n = \infty\) always, hence \(\liminf\lvert\nabla F(\hat x_n)\rvert = 0\).
The upgrade to \(\lim\) uses the Lipschitz continuity of \(\nabla F\), \(\gamma_n \to 0\), and the a.s.
convergence of the martingale \(\sum\gamma_n(w_nz_n - \sigma^2\nabla F)\), whose quadratic variation is
summable. This is the standard argument for gradient methods with errors (Bertsekas and
Tsitsiklis, 2000). \(\square\)

## P3. What the method converges to

**Proposition 3.** Under A1, A2, if \((\hat x_n)\) is bounded and the critical points of \(F\) are
isolated, then \(\hat x_n\) converges almost surely to a critical point of \(F\). The noise
\(w_n z_n\) has a covariance that is non-degenerate in every direction, so standard results on the
avoidance of unstable points (Pemantle; Brandière and Duflo) suggest that, under their regularity
conditions, the limit is a **local maximum of \(F\)**. We have not verified those conditions here.

So the recursive barycenter converges to a **mode of the Gaussian-blurred Boltzmann density**
\(e^{-\nu f} * \varphi_\sigma\), not to a minimizer of \(f\). Three regimes:

- \(\sigma \to 0\): \(F \to e^{-\nu f}\), and the modes tend to the local minimizers of \(f\);
- \(\nu \to \infty\) with \(\sigma\) fixed (Laplace's method; heuristic, assuming a unique
  nondegenerate global minimizer): \(e^{-\nu f}\) concentrates at the global minimizer, the blur only
  spreads it, and the dominant mode of \(F\) tends to the **global** minimizer;
- in between, the blur erases local minima of \(f\) that are narrow compared with \(\sigma\) or shallow
  compared with \(1/\nu\): a Gaussian homotopy. This is the mechanism by which the method can step over
  small local minima, and its limit is the price paid: a bias, quantified next.

## P4. Bias law

**Proposition 4.**

(a) *Quadratic \(f\).* If \(f(x) = \tfrac12 (x-x^*)^\top H (x-x^*) + c\) with \(H \succ 0\), then
\(e^{-\nu f}\) is a Gaussian centred at \(x^*\), and so is its convolution with \(\varphi_\sigma\):
\(\arg\max F = x^*\) **exactly**, for every \(\nu,\sigma\). This confirms the article's remark that a
quadratic approximation near the minimum removes the asymmetry problem.

(b) *Small \(\sigma\), \(f \in C^3\) with bounded derivatives and a nondegenerate minimizer \(x^*\)
(Hessian \(H\)).* The cumulant expansion
\(\log F(x) = -\nu f(x) - \tfrac{\nu\sigma^2}{2}\Delta f(x) + \tfrac{\nu^2\sigma^2}{2}\lvert\nabla f(x)\rvert^2 + O(\sigma^4)\)
gives the maximizer
\[
x_\sigma = x^* - \frac{\sigma^2}{2}\,H^{-1}\nabla(\Delta f)(x^*) + O(\sigma^4).
\]

(c) *One dimension, weak cubic asymmetry.* For \(f(u) = \tfrac{h}{2}u^2 + \tfrac{t}{6}u^3\), to first order
in \(t\) and for all \(\nu,\sigma\):
\[
\boxed{\;x_{\nu,\sigma} = -\,\frac{t}{2h}\;\frac{\sigma^2}{1 + \nu h\sigma^2}\;}
\]

*Proof of (c).* With \(a = \nu h\) and \(b = \sigma^{-2}\),
\(F(x) \propto \int e^{-a y^2/2 - b(y-x)^2/2}\,(1 - \tfrac{\nu t}{6}y^3)\,dy\). The Gaussian factor is
\(\mathcal N(\mu, s^2)\) in \(y\) with \(\mu = bx/(a+b)\) and \(s^2 = 1/(a+b)\), times
\(e^{-ab x^2/(2(a+b))}\). Hence
\(\log F = -\tfrac{ab}{2(a+b)}x^2 - \tfrac{\nu t}{6}(\mu^3 + 3\mu s^2) + \text{const} + O(t^2)\). Setting the
derivative to zero at first order gives \(x = -\nu t/(2a(a+b))\), which is the boxed formula. \(\square\)

**Reading the law.**

- The sign is opposite to \(f'''\): the bias points to the **flatter side**, as observed on the
  asymmetric valley.
- The dimensionless number \(\nu h\sigma^2\) sets the regime. It compares the blur variance
  \(\sigma^2\) with the width \(1/(\nu h)\) of the Boltzmann peak. If \(\nu h\sigma^2 \ll 1\), the bias is
  \(\approx -\tfrac{t}{2h}\sigma^2\): it depends on \(\sigma\), and \(\nu\) barely matters. If
  \(\nu h\sigma^2 \gg 1\), the bias is \(\approx -\tfrac{t}{2\nu h^2}\): it depends on \(\nu\), and \(\sigma\) barely
  matters. The two remedies, decaying \(\sigma\) and increasing \(\nu\), therefore work in different
  regimes. Only one of them is effective at a time.
- In \(d\) dimensions, (b) shows that the relevant asymmetry is \(\nabla(\Delta f)\), the gradient of
  the Laplacian, preconditioned by \(H^{-1}\).

## P5. Forgetting (λ < 1), heuristic

With \(\lambda < 1\), \(m_n = \lambda m_{n-1} + w_n \le W/(1-\lambda)\) stays bounded. Hence
\(r_n \ge (1-\lambda)\,w_n/W\), and \(\sum r_n^2 = \infty\) whenever the weights do not vanish: Lemma 2
no longer applies, and \(\hat x_n\) does **not** converge to a point. The recursion behaves like
constant-gain stochastic approximation with effective gain \(\varepsilon \approx 1-\lambda\)
(Kushner and Yin, ch. 8). Standard results then suggest:

- **stationary fluctuations** around a maximizer of \(F\) with standard deviation of order
  \(\sigma\sqrt{\varepsilon}\);
- **tracking**: if the maximizer moves at speed \(v\) per evaluation, a lag of order
  \(v/(\varepsilon\,\kappa)\), where \(\kappa\) is the local curvature of \(\log F\) in units of the
  step;
- **trade-off**: the total error \(\approx c_1\sigma\sqrt{\varepsilon} + c_2 v/\varepsilon\) is
  minimized at \(\varepsilon^* \propto (v/\sigma)^{2/3}\). Faster drift calls for more forgetting.

This is consistent with the adaptive-control example: the error drops sharply from
\(\lambda = 1\) to \(0.95\) and then flattens (0.039 at 0.95, 0.036 at 0.9).

## What is easy and what is open

**Done here:** the exact drift for any measurable \(f\); self-normalized steps; the logarithmic
travel budget; a.s. convergence of \(\nabla F(\hat x_n)\) under A1–A2; the identification of the limit
as a mode of \(e^{-\nu f} * \varphi_\sigma\); and a closed-form bias law.

**Within reach** (standard techniques, more work):

- rigorous avoidance of non-maxima of \(F\), by checking the conditions of the avoidance theorems;
- **rates** near a nondegenerate maximum, which should be \(O(1/\sqrt n)\)-type fluctuations
  modulated by the random gain \(n/m_n\);
- momentum (\(\zeta > 0\)), which turns the recursion into a heavy-ball stochastic approximation;
- the multidimensional version of the bias law (c).

**Hard or open:**

- **global convergence** with schedules \(\nu_n \to \infty\), \(\sigma_n \to 0\), which needs
  annealing-type conditions and is likely slow;
- **`adapt_sigma`**: \(\sigma\) changes \(F\) itself, so the target moves. Results for the 1/5 rule in
  evolution strategies exist for spherical functions only, and here success is measured against
  the random reference \(\bar f\);
- **`normalize`**, **restarts** and **noise** combined;
- the **complex** variant, which lacks the positivity that makes Lemma 2 and the Lyapunov argument
  work (see the [complex-ν review](complex_nu.md)).

## References

- Pait, F. *The Barycenter Method for Direct Optimization*, arXiv:1801.10533.
- Robbins, H. and Siegmund, D. A convergence theorem for nonnegative almost supermartingales (1971).
- Bertsekas, D. P. and Tsitsiklis, J. N. Gradient convergence in gradient methods with errors,
  *SIAM J. Optim.* (2000).
- Kushner, H. J. and Yin, G. G. *Stochastic Approximation and Recursive Algorithms and
  Applications*, Springer.
- Pemantle, R. Nonconvergence to unstable points in urn models and stochastic approximations,
  *Ann. Probab.* (1990); Brandière, O. and Duflo, M. (1996).
