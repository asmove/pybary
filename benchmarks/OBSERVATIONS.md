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
