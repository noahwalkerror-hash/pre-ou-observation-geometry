"""Display the observed GLE in the benchmark's bare-stiffness convention."""

from math import sqrt

import streamlit as st

from .model import Parameters, parameters


def _number(value: float) -> str:
    """Format a coefficient for TeX, including very small values near an endpoint."""
    significand, exponent_mark, exponent = f"{value:.6g}".partition("e")
    if exponent_mark:
        return rf"\left({significand}\times10^{{{int(exponent)}}}\right)"
    return significand


def _kernel(p: Parameters) -> str:
    """Closed causal kernel for nonnegative time at the selected angle."""
    if p.theta_deg == 0.0:
        return r"e^{-t}"
    if p.theta_deg == 90.0:
        return r"\cos t"

    # Insert G=e^(-alpha*t) S and G'=e^(-alpha*t)(C-alpha*S)
    # into the velocity kernel. Keeping S=sin(w*t)/w (or sinh(w*t)/w)
    # makes its finite limit t visible when the poles coincide.
    amplitude = _number(1 + p.gamma**2)
    slope = _number(p.alpha * p.kappa * (4 - p.kappa))
    if p.regime == "critical":
        carrier = rf"{amplitude}+{slope}\,t"
    else:
        frequency = _number(sqrt(abs(p.discriminant)) / 2)
        cos, sin = (r"\cosh", r"\sinh") if p.regime == "overdamped" else (r"\cos", r"\sin")
        argument = rf"\!\left({frequency}\,t\right)"
        carrier = rf"{amplitude}\,{cos}{argument}+{slope}\,\frac{{{sin}{argument}}}{{{frequency}}}"
    return rf"-{_number(p.gamma)}+e^{{-{_number(p.alpha)}t}}\!\left[{carrier}\right]"


def current_angle_equations(angle: float) -> None:
    """Render the angle-specific GLE, velocity kernel, and effective random force."""
    p = parameters(angle)
    if angle == 0.0:
        local_terms = r"\ddot q+q"
        force = r"\frac{1}{z+1}\,\widetilde\xi(z)"
    elif angle == 90.0:
        local_terms = r"\ddot q+\dot q"
        force = r"\widetilde\xi(z)"
    else:
        local_terms = rf"\ddot q+{_number(p.kappa)}\,\dot q+{_number(p.gamma)}\,q"
        force = (rf"\frac{{{_number(p.s)}(z^2+1)+{_number(p.c)}\,z}}"
                 rf"{{z^2+{_number(p.gamma)}\,z+{_number(p.kappa)}}}\,\widetilde\xi(z)")

    with st.container(border=True, key="angle_equations"):
        st.subheader(f"GLE and memory kernel at {angle:.8g}°")
        st.latex(local_terms + r"+\int_0^t\Gamma_{\rm fb}(t-\tau)\,\dot q(\tau)\,d\tau"
                 r"=\eta_\theta(t)")
        st.latex(r"\Gamma_{\rm fb}(t)=" + _kernel(p) + r",\qquad t\geq 0")
        st.latex(r"\widetilde\eta_\theta(z)=" + force)
        st.caption("The kernel acts on past velocities. The effective force comes from the same "
                   "unit white noise ξ in every view. Initial data are zero. "
                   "Numerical coefficients are rounded to six significant digits.")
