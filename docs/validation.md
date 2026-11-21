# Numerical checks

From the repository root, install the development dependencies and run the tests in a Python environment.

```sh
python -m pip install -r requirements-dev.txt
python -m pytest -q
```

| Check | Independent reference or observable |
| --- | --- |
| Rotation and dissipation | Symbolic velocity derivatives check the canonical momenta in both coordinate systems. The Euler–Lagrange equations, including the Rayleigh term, reproduce the rotated operator and rank-one damping matrix. |
| Poles and damping | The full determinant is angle-independent. The hidden poles satisfy the quadratic at the endpoints, in each damping regime and at the exact double root. |
| Hidden impulse response | A state-space matrix exponential and numerical Laplace integrals check the time-domain formula. Tests cover causality, continuity near criticality and finite values up to dimensionless time $10^6$. |
| Memory and noise | Both memory conventions reproduce the Schur complement. The reduced forcing uses the original scalar source. |
| Observation frame | Streamlit reruns check the shared angle after slider changes and presets, including the exact critical angle. With Node.js available, pytest also checks the SVG rotation and arc during a drag, before the slider commits. |
| App controls and displayed equations | Tests exercise both plots and their overlays, check the order of the derivation, and compare the coefficients printed in the selected-angle GLE and kernel with the model. |

GitHub Actions runs the suite on Linux (Python 3.11) and Windows (Python 3.14). Both jobs also start the app through `run.py` and check its local HTTP endpoint. To regenerate the two scientific figures with the development dependencies installed, run `python scripts/export_figures.py`. [Workflow](../.github/workflows/tests.yml)
