# Observation geometry in a single-bath PRE / OU model

Rotate the observation axis to see the hidden poles move in the left plot and the corresponding impulse response in the right. Select **Show memory kernel and dG/dt** to overlay the velocity memory kernel and the derivative of the response. The bath and the full-system poles stay fixed throughout the rotation.

The equations below the plots give the generalised Langevin equation (GLE), its velocity memory kernel, and the effective random force at the selected angle. The four derivation steps start from the dimensionless 0° OU reference, with unit masses, spring constant, velocity coupling, bath damping, and noise amplitude.

## Run locally

With Python 3.11–3.14 installed, run this command from the cloned or unzipped repository folder. [Download ZIP](https://github.com/noahwalkerror-hash/pre-ou-observation-geometry/archive/refs/heads/main.zip)

```sh
python3 run.py
```

On Windows, use `py run.py`. Open the local URL printed in the terminal. The first run downloads the dependencies into a project-local environment. Later runs reuse it.

![At 45 degrees, the left plot shows the poles and the right compares the hidden impulse response, its derivative, and the velocity memory kernel.](docs/benchmark-overview.png)

**Try the endpoints.** At 0° the velocity memory kernel is $e^{-t}$. At 90° it is $\cos t$, while the hidden impulse response is $\sin t$. Select the exact critical angle (≈24.4698°) to see the two hidden poles coincide.

[Model and derivation](docs/mathematics.md) · [Numerical checks](docs/validation.md)
