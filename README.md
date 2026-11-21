# Observation geometry in a single-bath PRE / OU model

Rotate the observation axis and watch the two poles of the hidden coordinate move across the complex plane. The adjacent plot shows the corresponding impulse response in time. The bath and the full-system poles stay fixed throughout the rotation.

## Run locally

With Python 3.11–3.14 installed, run this command from the cloned or unzipped repository folder. [Download ZIP](https://github.com/noahwalkerror-hash/pre-ou-observation-geometry/archive/refs/heads/main.zip)

```sh
python3 run.py
```

On Windows, use `py run.py`. Open the local URL printed in the terminal. The first run downloads the dependencies into a project-local environment. Later runs reuse it.

![Hidden poles in the complex plane and their causal impulse responses at five observation angles](docs/benchmark-overview.png)

**Try the critical angle.** At 24.27° the poles are still distinct and real. Select the exact critical preset (≈24.4698°) to see them coincide. At 90° the hidden impulse response is sin t and the velocity memory kernel is cos t.

[Model and derivation](docs/mathematics.md) · [Numerical checks](docs/validation.md)
