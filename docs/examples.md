# Examples

All examples live in [`examples/`](https://github.com/asmove/pybary/tree/main/examples).

| Example | What it shows |
|---|---|
| [`example.ipynb`](https://github.com/asmove/pybary/blob/main/examples/example.ipynb) ([Binder](https://mybinder.org/v2/gh/asmove/pybary/HEAD?labpath=examples%2Fexample.ipynb)) | Guided tour: quick start, ask/tell trajectories, `nu`/`sigma` schedules, noise robustness, interactive sliders. |
| [`example.py`](https://github.com/asmove/pybary/blob/main/examples/example.py) | Functional API, `minimize` and ask/tell in a few lines. |
| [`tracking.py`](https://github.com/asmove/pybary/blob/main/examples/tracking.py) | Tracking a moving optimum with the forgetting factor `lambda_`. |
| [`adaptive_control.py`](https://github.com/asmove/pybary/blob/main/examples/adaptive_control.py) | Direct adaptive control: tuning a controller gain online while the plant drifts, with the forgetting factor. |
| [`overview_experiments.py`](https://github.com/asmove/pybary/blob/main/examples/overview_experiments.py) | The three experiments of the 2021 overview (banana, perturbed quadratic, canoe) with and without `sigma` decay. |

![Ask/tell trajectories with constant nu and with schedules](images/valleys.png)

*From the notebook: with a constant `nu` the estimate settles between the valleys (left); increasing
`nu` and shrinking `sigma` over the run reaches the minimum at (0, 1) (right).*

![Estimated vs optimal controller gain over episodes](images/adaptive_control.png)

*From `adaptive_control.py`: the plant parameter drifts, so the optimal gain `k*` oscillates.
With `lambda_ = 0.95` the barycenter follows it; with `lambda_ = 1` it averages the whole history.*
