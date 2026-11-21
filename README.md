# Observation geometry in a single-bath PRE / OU model

Choose **Eliminate h · retain q** to follow the rotating observation direction, or **Eliminate y · retain x** for the fixed OU benchmark. Drag the angle slider to rotate the blue $q,h$ axes. The red arrow points along the fixed bath direction $+y$. The dashed line drops from its tip to the retained axis. The projected length is $\sin\theta$ on $q$ and zero on $x$. The formula beneath the diagram gives the bath virtual work.

The two plots show the poles and causal Green’s function of the eliminated coordinate. Select **Show memory kernel and dG/dt** to overlay the velocity memory kernel $K_\theta$ and the derivative of the response. The fixed $x,y$ reduction uses $K_0$ at every slider position. The full-system poles stay fixed throughout the rotation.

The equations below the plots give the generalised Langevin equation (GLE), its velocity memory kernel, and the effective random force at the selected angle. The four derivation steps start from the dimensionless 0° OU reference, with unit masses, spring constant, velocity coupling, bath damping, and noise amplitude.

## Run locally

With Python 3.11–3.14 installed, run this command from the cloned or unzipped repository folder. [Download ZIP](https://github.com/noahwalkerror-hash/pre-ou-observation-geometry/archive/refs/heads/main.zip)

```sh
python3 run.py
```

On Windows, use `py run.py`. Open the local URL printed in the terminal. The first run downloads the dependencies into a project-local environment. Later runs reuse it.

![The sidebar observation frame at the exact critical angle, with the double hidden pole and the time responses shown alongside.](docs/app-critical.jpg)

**Try 0° with either reduction.** The direct projection of the bath force onto $x=q$ vanishes. The white source $\xi$ still drives $\dot y$, which drives $x$. For zero initial data the reduced force satisfies $\widetilde\eta_0=\widetilde\xi/(z+1)$. Its exponential filter produces colored noise, and the velocity kernel is $K_0(t)=e^{-t}$ for $t\ge0$.

**Then rotate to 90°.** When eliminating $h$, $K_{90^\circ}(t)=\cos t$, $G_\theta(t)=\sin t$, and the noise on $q=y$ is white. Select the exact critical angle (≈24.4698°) to see the two hidden $h$ poles coincide. Switch to eliminating $y$ at the same angle to recover the fixed OU poles $0,-1$.

[Model and derivation](docs/mathematics.md) · [Numerical checks](docs/validation.md) · [Response plots at 45°](docs/benchmark-overview.png)
