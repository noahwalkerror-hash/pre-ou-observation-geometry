# Observation geometry in a single-bath PRE / OU model

Rotate the observation axis to compare the Laplace poles, the hidden impulse response, and the memory kernel acting on the observed velocity. All three plots share one angle. The bath and the full-system poles stay fixed as the hidden poles move.

## Run locally

With Python 3.11–3.14 installed, run this command from the cloned or unzipped repository folder. [Download ZIP](https://github.com/noahwalkerror-hash/pre-ou-observation-geometry/archive/refs/heads/main.zip)

```sh
python3 run.py
```

On Windows, use `py run.py`. Open the local URL printed in the terminal. The first run downloads the dependencies into a project-local environment. Later runs reuse it.

![Laplace poles, hidden Green functions, and velocity memory kernels for a single bath at selected observation angles](docs/benchmark-overview.png)

**Try the endpoints.** At 0° the velocity memory kernel is $e^{-t}$. At 90° it is $\cos t$, while the hidden impulse response is $\sin t$. Select the exact critical angle (≈24.4698°) to see the two hidden poles coincide.

[Model and derivation](docs/mathematics.md) · [Numerical checks](docs/validation.md)
