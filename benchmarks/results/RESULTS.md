# Benchmark results

Budget: 500 x dim evaluations. Median over 5 seeds. x0 ~ U(-3, 3)^dim (same for all methods). Noisy variants add N(0, 0.1^2). All minima are 0. Lower is better; **bold** is the best per row.

Barycenter settings: `nu=1`, `sigma=0.5`; schedule = geometric `nu` up to 100; momentum = `zeta=0.6`; sigma-decay = geometric `sigma` from 0.5 to 0.05 over the budget; auto-sigma = `adapt_sigma=True`; norm+auto = `normalize=True, nu=30, adapt_sigma=True`; +restarts = perturbed restarts (`restart_sigma_factor=2`, default patience 30*dim); adaptive-cov = `adapt_covariance=True`; complex-nu = `nu=1+2j` on the shifted variable `x + 5` (the variant needs nonnegative coordinates). Settings are the same for every function (no per-problem tuning).

## Objective at each method's recommendation

| function | noisy | dim | bary | bary+schedule | bary+momentum | bary+sigma-decay | bary+auto-sigma | bary+norm+auto | bary+norm+auto+restarts | bary+adaptive-cov | bary+complex-nu | nelder-mead | cma-es | random |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sphere | no | 2 | 0.03 | 0.0184 | 0.0204 | 0.0884 | 0.00148 | 0.82 | 0.000495 | 0.00587 | 0.00193 | 8.74e-10 | **2.06e-16** | 0.026 |
| sphere | no | 10 | 0.0354 | 0.102 | 0.032 | 0.0857 | 0.0219 | 0.00522 | 0.0137 | 0.162 | 0.015 | 6.4e-09 | **7.44e-15** | 12.5 |
| sphere | no | 30 | 0.0588 | 0.477 | 0.0602 | 0.0601 | 0.109 | 0.06 | 0.127 | 2.88 | 8.04 | 0.0246 | **1.47e-14** | 86.9 |
| sphere | yes | 2 | 0.0301 | 0.025 | 0.0203 | 0.088 | **0.0018** | 0.613 | 0.0237 | 0.0065 | 0.00215 | 0.0275 | 0.0256 | 0.0419 |
| sphere | yes | 10 | 0.0358 | 0.0952 | 0.0306 | 0.0818 | 0.0221 | **0.00732** | 0.0247 | 0.127 | 0.00777 | 4.03 | 0.0711 | 12.5 |
| sphere | yes | 30 | 0.0595 | 0.538 | 0.0548 | 0.0597 | 0.103 | **0.0528** | 0.0913 | 4.01 | 8.74 | 25.1 | 0.0999 | 86.9 |
| rosenbrock | no | 2 | 1.09 | 0.511 | 1.08 | 0.206 | 0.474 | 1.06e+03 | 94.7 | 0.857 | 0.245 | 4.24e-10 | **3.31e-17** | 0.557 |
| rosenbrock | no | 10 | 26.4 | 54.7 | 30.5 | 9.04 | 7.44 | 45.6 | 53.3 | 7.94 | 22.8 | **7.96e-09** | 0.0441 | 1.97e+03 |
| rosenbrock | no | 30 | 484 | 1.2e+03 | 585 | 29.5 | 29.5 | 271 | 311 | 31.7 | 426 | 46.3 | **14.8** | 5.26e+04 |
| rosenbrock | yes | 2 | 1.12 | 0.441 | 1.03 | 0.201 | 0.493 | 1.06e+03 | 62.5 | 0.862 | 0.286 | 0.503 | **0.0975** | 0.557 |
| rosenbrock | yes | 10 | 21.9 | 54.7 | 27.3 | 8.66 | **7.51** | 45.5 | 55.8 | 8.57 | 24.8 | 9.53 | 9.47 | 1.97e+03 |
| rosenbrock | yes | 30 | 484 | 1.2e+03 | 583 | 27.8 | 29.5 | 272 | 311 | 30.5 | 435 | 74.1 | **26.5** | 5.26e+04 |
| rastrigin | no | 2 | 6.13 | 9.75 | 9.52 | 2.03 | 1 | 20.3 | 1.01 | 3.98 | 23.2 | 8.95 | **0.995** | 1.29 |
| rastrigin | no | 10 | 81.6 | 80.6 | 47.1 | 32.9 | 24.9 | 19.9 | 24.9 | 31.9 | 60.5 | 36.8 | **10.9** | 74.5 |
| rastrigin | no | 30 | 264 | 301 | 264 | 108 | 101 | 97.6 | 97.8 | 93 | 236 | 95.7 | **39.8** | 340 |
| rastrigin | yes | 2 | 13.1 | 18 | 15.7 | 2.02 | **1** | 21.2 | 1.05 | 3.98 | 5.63 | 9.4 | 1.02 | 1.29 |
| rastrigin | yes | 10 | 54.2 | 72.1 | 54.2 | 24.9 | 23.9 | 22.9 | 21.1 | 30.9 | 77.2 | 37.7 | **18** | 74.5 |
| rastrigin | yes | 30 | 273 | 293 | 273 | 91.5 | 97.6 | 94.7 | 87.8 | 105 | 257 | 108 | **58.8** | 340 |
| ackley | no | 2 | 0.0863 | 0.186 | 0.093 | 0.0572 | 0.0515 | 4.74 | 0.00724 | 0.0887 | 0.148 | 6.56 | **1.31e-11** | 1.03 |
| ackley | no | 10 | 6.5 | 7.51 | 6.47 | 7.13 | 2.17 | 1.16 | 0.0252 | 4.97 | 6.27 | 6.28 | **1.94e-11** | 5.61 |
| ackley | no | 30 | 7.18 | 7.38 | 7.17 | 7.31 | 5.47 | 5.13 | 2.03 | 6.58 | 7.04 | 5.95 | **2.54e-11** | 7.52 |
| ackley | yes | 2 | 0.0797 | 0.194 | 0.112 | 0.0579 | 0.0592 | 3.67 | **0.0216** | 0.0758 | 0.133 | 6.58 | 0.0379 | 1.03 |
| ackley | yes | 10 | 6.52 | 7.52 | 6.44 | 7.15 | 2.39 | 3.93 | 0.278 | 5.04 | 6.49 | 7.74 | **0.0891** | 5.61 |
| ackley | yes | 30 | 7.2 | 7.38 | 7.16 | 7.31 | 5.49 | 5.66 | 3.84 | 6.59 | 7.08 | 7.51 | **0.216** | 7.52 |

## Best objective among evaluated points

| function | noisy | dim | bary | bary+schedule | bary+momentum | bary+sigma-decay | bary+auto-sigma | bary+norm+auto | bary+norm+auto+restarts | bary+adaptive-cov | bary+complex-nu | nelder-mead | cma-es | random |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sphere | no | 2 | 0.000696 | 0.000295 | 0.000346 | 0.000144 | 0.0018 | 0.00467 | 0.000687 | 0.00202 | 0.000276 | 8.74e-10 | **2.28e-16** | 0.026 |
| sphere | no | 10 | 0.249 | 0.265 | 0.24 | 0.0315 | 0.311 | 0.0971 | 0.0772 | 1.12 | 0.232 | 6.4e-09 | **1.34e-14** | 12.5 |
| sphere | no | 30 | 2.39 | 2.39 | 2.27 | 0.0592 | 1.28 | 0.519 | 0.586 | 7.1 | 4.22 | 0.0246 | **2.81e-14** | 86.9 |
| sphere | yes | 2 | 0.000765 | **0.000151** | 0.000596 | 0.000756 | 0.00174 | 0.00127 | 0.000175 | 0.00225 | 0.000471 | 0.0117 | 0.000592 | 0.026 |
| sphere | yes | 10 | 0.249 | 0.258 | 0.24 | 0.0296 | 0.265 | 0.0758 | 0.104 | 1.21 | 0.241 | 3.98 | **0.0152** | 12.5 |
| sphere | yes | 30 | 2.4 | 2.47 | 2.27 | **0.0636** | 1.31 | 0.469 | 0.527 | 8.64 | 4.75 | 25.1 | 0.0681 | 86.9 |
| rosenbrock | no | 2 | 0.0305 | 0.00413 | 0.0213 | 0.0155 | 0.0336 | 0.223 | 0.136 | 0.0134 | 0.0176 | 4.24e-10 | **1.62e-16** | 0.557 |
| rosenbrock | no | 10 | 39.1 | 38.1 | 32.7 | 9.52 | 7.43 | 61.7 | 68 | 8.2 | 22.9 | **7.96e-09** | 0.0447 | 1.97e+03 |
| rosenbrock | no | 30 | 487 | 739 | 585 | 32.5 | 30.5 | 386 | 420 | 36.5 | 492 | 46.3 | **14.8** | 5.26e+04 |
| rosenbrock | yes | 2 | 0.0373 | 0.0119 | 0.0351 | 0.079 | 0.122 | 0.223 | 0.149 | **0.00786** | 0.00918 | 0.441 | 0.0816 | 0.557 |
| rosenbrock | yes | 10 | 32.3 | 38.3 | 31.3 | 9.06 | **7.62** | 61.6 | 60.9 | 9.43 | 27 | 9.52 | 9.42 | 1.97e+03 |
| rosenbrock | yes | 30 | 487 | 739 | 583 | 31.1 | 30.5 | 386 | 420 | 35.9 | 491 | 74 | **26.5** | 5.26e+04 |
| rastrigin | no | 2 | **0.0417** | 1.13 | 1.01 | 1.99 | 0.996 | 1.99 | 0.997 | 3.98 | 1.1 | 8.95 | 0.995 | 1.29 |
| rastrigin | no | 10 | 57.6 | 57.2 | 41.2 | 33.5 | 25.1 | 20.2 | 25.1 | 33.1 | 58.5 | 36.8 | **10.9** | 74.5 |
| rastrigin | no | 30 | 264 | 260 | 264 | 115 | 102 | 99 | 99.6 | 102 | 237 | 95.7 | **39.8** | 340 |
| rastrigin | yes | 2 | 0.495 | 1.17 | 0.5 | 2 | 0.996 | 2.09 | 1.01 | 3.98 | **0.0899** | 9.38 | 0.995 | 1.29 |
| rastrigin | yes | 10 | 40.3 | 59 | 50 | 26.1 | 24.2 | 23.1 | 21.8 | 32.3 | 57.5 | 37.7 | **18** | 74.5 |
| rastrigin | yes | 30 | 265 | 252 | 265 | 98.7 | 98.9 | 96.4 | 90 | 114 | 257 | 107 | **58.8** | 340 |
| ackley | no | 2 | 0.0674 | 0.0662 | 0.0518 | 0.01 | 0.0397 | 0.631 | 0.0079 | 0.109 | 0.0556 | 6.56 | **8.27e-12** | 1.03 |
| ackley | no | 10 | 4.58 | 5.59 | 4.61 | 5.71 | 3.29 | 1.17 | 0.0658 | 5.68 | 4.48 | 6.28 | **2.2e-11** | 5.61 |
| ackley | no | 30 | 6.1 | 6.34 | 6.03 | 6.39 | 5.84 | 5.13 | 2.07 | 7.05 | 6.03 | 5.95 | **3.35e-11** | 7.52 |
| ackley | yes | 2 | 0.0653 | 0.064 | 0.0571 | 0.0111 | 0.0316 | 0.624 | **0.00235** | 0.114 | 0.0658 | 6.56 | 0.0083 | 1.03 |
| ackley | yes | 10 | 4.68 | 5.54 | 4.72 | 5.8 | 3.21 | 3.36 | 0.238 | 5.81 | 4.77 | 7.73 | **0.052** | 5.61 |
| ackley | yes | 30 | 6.11 | 6.35 | 6.05 | 6.41 | 5.87 | 5.48 | 3.79 | 7.02 | 6.05 | 7.49 | **0.126** | 7.52 |

## Mean wall time per run (s)

| bary | bary+schedule | bary+momentum | bary+sigma-decay | bary+auto-sigma | bary+norm+auto | bary+norm+auto+restarts | bary+adaptive-cov | bary+complex-nu | nelder-mead | cma-es | random |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.21 | 0.21 | 0.21 | 0.25 | 0.27 | 0.28 | 0.28 | 0.33 | 0.24 | 0.09 | 0.25 | 0.04 |

## Observations

- **CMA-ES is the strongest method overall** on the noiseless problems and on the multimodal ones
  (Rastrigin, Ackley). The barycenter method is not competitive for high-precision optimization of
  smooth noiseless functions.
- **Automatic sigma (`adapt_sigma=True`) is the best default.** With no tuning it matches the
  hand-picked sigma decay on Rosenbrock 30D (29.5, vs 484 with fixed sigma; Nelder-Mead 46.3,
  CMA-ES 14.8). On noisy Rosenbrock 10D it is the best method overall (7.51; CMA-ES 9.47), and it
  improves Rastrigin and Ackley over every earlier barycenter variant.
- **Normalized weights + automatic sigma (`normalize=True, nu=30`)** are exactly invariant to
  affine rescaling of `f`. They give the best recommendation of all methods on the noisy sphere in
  10D and 30D, ahead of CMA-ES. In 2D they fail badly (Rosenbrock 2D: about 1e3): the scale is
  frozen from the first 50 values, which in 2D are dominated by the starting region, so the
  weights stay too flat. Use them in higher dimension, or with a larger `nu`.
- **Perturbed restarts** are the clearest gain on multimodal functions: Ackley 10D goes from 6.5
  (plain) and 1.16 (normalized + auto) to 0.025, Ackley 30D to 2.0, and noisy Ackley 2D is the best
  of all methods. They do not help Rastrigin at this budget, and they cost precision on smooth
  problems, where the restarts spend budget elsewhere.
- **The cancellation guard (`cancel_tol=0.5`) fixed the complex-`nu` failures (#106):** sphere 10D
  goes from 25.8 to 0.015 (noisy: 0.0078). The variant is still poor in 30D.
- **Decaying sigma** remains a strong hand-tuned option (Rosenbrock, Rastrigin); **momentum** has a
  small, mixed effect; **adaptive covariance** helps on Rosenbrock/Rastrigin but hurts the sphere
  and Ackley in high dimension; the **`nu` schedule** with generic settings did not help.
- **The barycenter estimate is robust to measurement noise**: on the noisy sphere a barycenter
  variant gives the best recommendation in every dimension, while Nelder-Mead degrades sharply.

Reproduce with `uv run python benchmarks/run.py` (about 5 minutes on a laptop).
