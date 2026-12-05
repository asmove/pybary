# Benchmark results

Budget: 500 x dim evaluations. Median over 5 seeds. x0 ~ U(-3, 3)^dim (same for all methods). Noisy variants add N(0, 0.1^2). All minima are 0. Lower is better; **bold** is the best per row.

Barycenter settings: `nu=1`, `sigma=0.5`; schedule = geometric `nu` up to 100; momentum = `zeta=0.6`; sigma-decay = geometric `sigma` from 0.5 to 0.05 over the budget; adaptive-cov = `adapt_covariance=True`; complex-nu = `nu=1+2j` on the shifted variable `x + 5` (the variant needs nonnegative coordinates). Settings are the same for every function (no per-problem tuning).

## Objective at each method's recommendation

| function | noisy | dim | bary | bary+schedule | bary+momentum | bary+sigma-decay | bary+adaptive-cov | bary+complex-nu | nelder-mead | cma-es | random |
|---|---|---|---|---|---|---|---|---|---|---|---|
| sphere | no | 2 | 0.03 | 0.0184 | 0.0204 | 0.0884 | 0.00587 | 0.0029 | 8.74e-10 | **2.06e-16** | 0.026 |
| sphere | no | 10 | 0.0354 | 0.102 | 0.032 | 0.0857 | 0.162 | 25.8 | 6.4e-09 | **7.44e-15** | 12.5 |
| sphere | no | 30 | 0.0588 | 0.477 | 0.0602 | 0.0601 | 2.88 | 21.2 | 0.0246 | **1.47e-14** | 86.9 |
| sphere | yes | 2 | 0.0301 | 0.025 | 0.0203 | 0.088 | 0.0065 | **0.00171** | 0.0275 | 0.0256 | 0.0419 |
| sphere | yes | 10 | 0.0358 | 0.0952 | **0.0306** | 0.0818 | 0.127 | 18 | 4.03 | 0.0711 | 12.5 |
| sphere | yes | 30 | 0.0595 | 0.538 | **0.0548** | 0.0597 | 4.01 | 26 | 25.1 | 0.0999 | 86.9 |
| rosenbrock | no | 2 | 1.09 | 0.511 | 1.08 | 0.206 | 0.857 | 0.24 | 4.24e-10 | **3.31e-17** | 0.557 |
| rosenbrock | no | 10 | 26.4 | 54.7 | 30.5 | 9.04 | 7.94 | 22.8 | **7.96e-09** | 0.0441 | 1.97e+03 |
| rosenbrock | no | 30 | 484 | 1.2e+03 | 585 | 29.5 | 31.7 | 426 | 46.3 | **14.8** | 5.26e+04 |
| rosenbrock | yes | 2 | 1.12 | 0.441 | 1.03 | 0.201 | 0.862 | 0.286 | 0.503 | **0.0975** | 0.557 |
| rosenbrock | yes | 10 | 21.9 | 54.7 | 27.3 | 8.66 | **8.57** | 27.4 | 9.53 | 9.47 | 1.97e+03 |
| rosenbrock | yes | 30 | 484 | 1.2e+03 | 583 | 27.8 | 30.5 | 435 | 74.1 | **26.5** | 5.26e+04 |
| rastrigin | no | 2 | 6.13 | 9.75 | 9.52 | 2.03 | 3.98 | 16.5 | 8.95 | **0.995** | 1.29 |
| rastrigin | no | 10 | 81.6 | 80.6 | 47.1 | 32.9 | 31.9 | 60.5 | 36.8 | **10.9** | 74.5 |
| rastrigin | no | 30 | 264 | 301 | 264 | 108 | 93 | 236 | 95.7 | **32.8** | 340 |
| rastrigin | yes | 2 | 13.1 | 18 | 15.7 | 2.02 | 3.98 | 1.13 | 9.4 | **1.02** | 1.29 |
| rastrigin | yes | 10 | 54.2 | 72.1 | 54.2 | 24.9 | 30.9 | 69.1 | 37.7 | **18** | 74.5 |
| rastrigin | yes | 30 | 273 | 293 | 273 | 91.5 | 105 | 257 | 108 | **60.8** | 340 |
| ackley | no | 2 | 0.0863 | 0.186 | 0.093 | 0.0572 | 0.0887 | 0.26 | 6.56 | **1.31e-11** | 1.03 |
| ackley | no | 10 | 6.5 | 7.51 | 6.47 | 7.13 | 4.97 | 6.27 | 6.28 | **1.94e-11** | 5.61 |
| ackley | no | 30 | 7.18 | 7.38 | 7.17 | 7.31 | 6.58 | 7.04 | 5.95 | **2.54e-11** | 7.52 |
| ackley | yes | 2 | 0.0797 | 0.194 | 0.112 | 0.0579 | 0.0758 | 0.192 | 6.58 | **0.0379** | 1.03 |
| ackley | yes | 10 | 6.52 | 7.52 | 6.44 | 7.15 | 5.04 | 6.49 | 7.74 | **0.0891** | 5.61 |
| ackley | yes | 30 | 7.2 | 7.38 | 7.16 | 7.31 | 6.59 | 7.08 | 7.51 | **0.216** | 7.52 |

## Best objective among evaluated points

| function | noisy | dim | bary | bary+schedule | bary+momentum | bary+sigma-decay | bary+adaptive-cov | bary+complex-nu | nelder-mead | cma-es | random |
|---|---|---|---|---|---|---|---|---|---|---|---|
| sphere | no | 2 | 0.000696 | 0.000295 | 0.000346 | 0.000144 | 0.00202 | 0.000639 | 8.74e-10 | **2.28e-16** | 0.026 |
| sphere | no | 10 | 0.249 | 0.265 | 0.24 | 0.0315 | 1.12 | 2.82 | 6.4e-09 | **1.34e-14** | 12.5 |
| sphere | no | 30 | 2.39 | 2.39 | 2.27 | 0.0592 | 7.1 | 9.76 | 0.0246 | **2.81e-14** | 86.9 |
| sphere | yes | 2 | 0.000765 | **0.000151** | 0.000596 | 0.000756 | 0.00225 | 0.000782 | 0.0117 | 0.000592 | 0.026 |
| sphere | yes | 10 | 0.249 | 0.258 | 0.24 | 0.0296 | 1.21 | 0.928 | 3.98 | **0.0152** | 12.5 |
| sphere | yes | 30 | 2.4 | 2.47 | 2.27 | **0.0636** | 8.64 | 10.4 | 25.1 | 0.0681 | 86.9 |
| rosenbrock | no | 2 | 0.0305 | 0.00413 | 0.0213 | 0.0155 | 0.0134 | 0.0111 | 4.24e-10 | **1.62e-16** | 0.557 |
| rosenbrock | no | 10 | 39.1 | 38.1 | 32.7 | 9.52 | 8.2 | 22.9 | **7.96e-09** | 0.0447 | 1.97e+03 |
| rosenbrock | no | 30 | 487 | 739 | 585 | 32.5 | 36.5 | 492 | 46.3 | **14.9** | 5.26e+04 |
| rosenbrock | yes | 2 | 0.0373 | 0.0119 | 0.0351 | 0.079 | **0.00786** | 0.0164 | 0.441 | 0.0816 | 0.557 |
| rosenbrock | yes | 10 | 32.3 | 38.3 | 31.3 | **9.06** | 9.43 | 27 | 9.52 | 9.42 | 1.97e+03 |
| rosenbrock | yes | 30 | 487 | 739 | 583 | 31.1 | 35.9 | 491 | 74 | **26.5** | 5.26e+04 |
| rastrigin | no | 2 | **0.0417** | 1.13 | 1.01 | 1.99 | 3.98 | 1.1 | 8.95 | 0.995 | 1.29 |
| rastrigin | no | 10 | 57.6 | 57.2 | 41.2 | 33.5 | 33.1 | 58.5 | 36.8 | **10.9** | 74.5 |
| rastrigin | no | 30 | 264 | 260 | 264 | 115 | 102 | 237 | 95.7 | **32.8** | 340 |
| rastrigin | yes | 2 | 0.495 | 1.17 | 0.5 | 2 | 3.98 | **0.107** | 9.38 | 0.995 | 1.29 |
| rastrigin | yes | 10 | 40.3 | 59 | 50 | 26.1 | 32.3 | 57.5 | 37.7 | **18** | 74.5 |
| rastrigin | yes | 30 | 265 | 252 | 265 | 98.7 | 114 | 257 | 107 | **60.7** | 340 |
| ackley | no | 2 | 0.0674 | 0.0662 | 0.0518 | 0.01 | 0.109 | 0.0433 | 6.56 | **8.27e-12** | 1.03 |
| ackley | no | 10 | 4.58 | 5.59 | 4.61 | 5.71 | 5.68 | 4.48 | 6.28 | **2.2e-11** | 5.61 |
| ackley | no | 30 | 6.1 | 6.34 | 6.03 | 6.39 | 7.05 | 6.03 | 5.95 | **3.44e-11** | 7.52 |
| ackley | yes | 2 | 0.0653 | 0.064 | 0.0571 | 0.0111 | 0.114 | 0.109 | 6.56 | **0.0083** | 1.03 |
| ackley | yes | 10 | 4.68 | 5.54 | 4.72 | 5.8 | 5.81 | 4.77 | 7.73 | **0.052** | 5.61 |
| ackley | yes | 30 | 6.11 | 6.35 | 6.05 | 6.41 | 7.02 | 6.05 | 7.49 | **0.126** | 7.52 |

## Mean wall time per run (s)

| bary | bary+schedule | bary+momentum | bary+sigma-decay | bary+adaptive-cov | bary+complex-nu | nelder-mead | cma-es | random |
|---|---|---|---|---|---|---|---|---|
| 0.16 | 0.17 | 0.17 | 0.21 | 0.28 | 0.20 | 0.08 | 0.25 | 0.04 |

## Observations

- **CMA-ES is the strongest method overall** on these noiseless problems and on the multimodal
  ones (Rastrigin, Ackley). The barycenter method with generic settings is not competitive for
  high-precision optimization of smooth noiseless functions.
- **Decaying sigma is the most effective extension** (`bary+sigma-decay`, as in all experiments of
  the 2021 overview). Rosenbrock 30D: 484 to 29.5 (Nelder-Mead 46.3, CMA-ES 14.8); Rastrigin 30D:
  264 to 108, and on noisy Rastrigin 30D it beats Nelder-Mead (91.5 vs 108). The best evaluated
  point on the 30D sphere improves from 2.39 to 0.059. It is slightly worse on Ackley in high
  dimension, where shrinking the exploration early traps the search.
- **The barycenter estimate is robust to measurement noise.** On the noisy sphere in 10 and 30
  dimensions the best recommendation is a barycenter variant (`bary+momentum`), ahead of CMA-ES
  and well ahead of Nelder-Mead, which degrades sharply with noise.
- **Momentum (`zeta=0.6`)** has a small effect: slightly better on the sphere and noisy sphere,
  worse on Rosenbrock 30D (585 vs 484).
- **`xhat` vs best point.** In low dimension the best evaluated point beats the estimate (averaging
  bias); in 10 and 30 dimensions on the sphere the estimate beats the best point, because averaging
  cancels the exploration noise.
- **Adaptive covariance (experimental)** gives gains similar to sigma decay on Rosenbrock and
  Rastrigin, but is worse on the sphere and Ackley in high dimension. It stays opt-in.
- **`nu` schedule** with these generic settings did not help and often hurt.
- **Complex `nu`** helps in 2D (notably noisy Rastrigin) but is worse in 10/30D in this setup,
  where the shift to nonnegative coordinates and the fixed imaginary part are crude choices.

Reproduce with `python benchmarks/run.py` (about 3 minutes on a laptop).
