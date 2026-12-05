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
