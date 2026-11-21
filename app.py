"""Explore the hidden response of a fixed, single-bath PRE/OU model."""
from __future__ import annotations

import csv
import io

import numpy as np
import streamlit as st

from pre_ou.figures import green_figure, memory_figure, pole_figure
from pre_ou.model import (
    CRITICAL_DEG, coordinate_memory, green, green_derivative, hidden_poles,
    memory_coefficients, parameters, velocity_memory,
)

st.set_page_config(page_title="Single-bath PRE/OU benchmark", page_icon="∠", layout="wide")
st.markdown("""
<style>
.block-container {padding-top: 2.5rem; padding-bottom: 2rem; max-width: 1450px;}
h1 {font-size: 2rem !important; letter-spacing: -.035em;}
h2 {font-size: 1.2rem !important;}
h3 {font-size: 1.05rem !important;}
[data-testid="stMetricValue"] {font-size: 1.15rem;}
</style>
""", unsafe_allow_html=True)

REGIME_LABELS = {
    "overdamped": "Overdamped",
    "critical": "Critical",
    "underdamped": "Underdamped",
    "marginal": "Marginal",
    "undamped": "Undamped",
}


def set_angle(value: float) -> None:
    st.session_state["theta_deg"] = float(value)


st.session_state.setdefault("theta_deg", 45.0)
with st.sidebar:
    st.header("Observation angle")
    angle = st.slider("Angle θ (degrees)", 0.0, 90.0, step=0.01, format="%.6f°", key="theta_deg")
    presets = st.columns(3)
    for col, value in zip(presets, [0.0, 45.0, 90.0]):
        col.button(f"{value:g}°", key=f"preset_{int(value)}", on_click=set_angle,
                   args=(value,), use_container_width=True)
    st.button("Exact critical angle", key="critical_preset", on_click=set_angle,
              args=(CRITICAL_DEG,), use_container_width=True)
    st.button("Near critical · 24.27°", key="nearcritical_preset", on_click=set_angle,
              args=(24.27,), use_container_width=True)
    st.caption(f"θc = arcsin(√2 − 1) ≈ {CRITICAL_DEG:.8f}°. At 24.27°, the hidden poles are still real and distinct.")
    st.divider()
    st.subheader("Time response")
    tmax = st.slider("Time window", 5, 100, 20, step=5, key="tmax")
    show_derivative = st.checkbox("Show dG/dt", key="show_derivative")

p = parameters(angle)
times = np.linspace(0, float(tmax), 1801)
st.title("Single-bath PRE/OU benchmark")
st.write("Rotate the observed coordinate Q and its hidden complement H. "
         "The hidden poles move while the full-system poles stay fixed.")
left, right = st.columns(2, gap="medium")
with left:
    st.subheader("Laplace poles")
    st.plotly_chart(pole_figure(angle), use_container_width=True, key="poles_plot")
    roots = hidden_poles(angle)
    st.caption("Hidden poles  " + ",  ".join(f"{r.real:.6f}{r.imag:+.6f}i" for r in roots))
with right:
    st.subheader("Causal Green’s function")
    st.plotly_chart(green_figure(angle, times, show_derivative=show_derivative),
                    use_container_width=True, key="green_plot")
    st.caption("Hidden displacement after a unit impulse. G(0) = 0 and G′(0⁺) = 1. Time is dimensionless.")

metrics = st.columns([1, 1, 1, 1.25])
for col, label, value in zip(metrics, ["sin θ", "cos θ", "Discriminant Δ", "Hidden damping"],
                             [f"{p.s:.6f}", f"{p.c:.6f}", f"{p.discriminant:+.6g}", REGIME_LABELS[p.regime]]):
    col.metric(label, value)
st.latex(r"\widetilde G_\theta(z)=\frac{1}{D^\theta_{HH}(z)},\qquad D^\theta_{HH}(z)=z^2+\cos^2\!\theta\,z+\sin^2\!\theta")

if p.regime == "critical":
    st.success("Exact critical angle. The hidden poles coincide at −(√2 − 1). "
               "The repeated-root response is G(t) = t exp[−(√2 − 1)t] for t ≥ 0.")
elif angle == 0.0:
    st.info("At 0°, the zero pole gives G(t) = 1 − exp(−t). The velocity memory kernel is exp(−t) for t ≥ 0.")
elif angle == 90.0:
    st.info("At 90°, G(t) = sin t. The velocity memory kernel and G′(t) both equal cos t for t > 0.")
elif abs(angle - 24.27) < 1e-9:
    st.info(f"At 24.27°, the hidden block is overdamped. Its two real poles merge {CRITICAL_DEG - angle:.6f}° higher.")

with st.expander("Rotated Lagrangian"):
    st.markdown("**Original coordinates and observation angle**")
    st.latex(r"L=\frac12(\dot X^2+\dot Y^2)-\frac12X^2-Y\dot X-U_{\rm th}(S)")
    st.latex(r"Q=cX+sY,\quad H=-sX+cY,\qquad c=\cos\theta,\quad s=\sin\theta")
    st.markdown("**Full Lagrangian**")
    st.latex(r"L_\theta=\frac12(\dot Q^2+\dot H^2)-\frac12(cQ-sH)^2-(sQ+cH)(c\dot Q-s\dot H)-U_{\rm th}(S)")
    st.caption(f"At θ = {angle:.10f}°")
    st.latex(rf"L_\theta=\frac12(\dot Q^2+\dot H^2)-\frac12({p.c:.6f}Q-{p.s:.6f}H)^2-({p.s:.6f}Q+{p.c:.6f}H)({p.c:.6f}\dot Q-{p.s:.6f}\dot H)-U_{{\rm th}}(S)")
    st.markdown("**Equivalent form up to a total time derivative**")
    st.latex(r"L_\theta=L_\theta^{\rm sym}+\frac{dF_\theta}{dt},\qquad F_\theta=-\frac{cs}{2}Q^2+\frac{cs}{2}H^2+\frac{s^2-c^2}{2}QH")
    st.latex(r"L_\theta^{\rm sym}=\frac12(\dot Q^2+\dot H^2)-\frac12(cQ-sH)^2+\frac12(Q\dot H-H\dot Q)-U_{\rm th}(S)")
    st.caption("Each slider position represents a fixed angle throughout the motion.")

with st.expander("Rotated operator and full-system poles"):
    st.latex(r"R_\theta=\begin{pmatrix}c&s\\-s&c\end{pmatrix},\qquad D^\theta=R_\theta D R_\theta^{T}")
    st.latex(r"D^\theta(z)=\begin{pmatrix}z^2+s^2z+c^2&(cs-1)z-cs\\(cs+1)z-cs&z^2+c^2z+s^2\end{pmatrix}")
    st.latex(r"\det D^\theta(z)=\det D(z)=z\,(z^3+z^2+2z+1)")
    st.write("The four full-system poles are the zeros of this determinant. "
             "The two hidden poles are the zeros of the lower-right matrix entry.")
    st.latex(r"D_{\rm eff}^\theta=D_{QQ}^\theta-D_{QH}^\theta(D_{HH}^\theta)^{-1}D_{HQ}^\theta=\frac{\det D}{D_{HH}^\theta}")
    st.caption("These transfer functions assume zero initial data. A particular observed response can have pole cancellations.")
    st.latex(rf"\gamma=\cos^2\theta={p.gamma:.8f},\qquad \omega_0=\sin\theta={p.s:.8f},\qquad \Delta=\gamma^2-4\omega_0^2")

with st.expander("Memory kernels"):
    st.write("Eliminating H introduces the off-diagonal coupling operators. The resulting memory kernel "
             "depends on whether the convolution acts on the coordinate Q or on its velocity.")
    st.latex(r"b=cs,\quad m=1-b^2,\quad A=2b^2-mc^2,\quad B=-b^2-ms^2")
    st.latex(r"D_{\rm eff}^\theta(z)=z^2+s^2z+c^2+m+\underbrace{\frac{Az+B}{D_{HH}^\theta(z)}}_{\widetilde{\mathcal K}_{Q,\rm reg}^\theta(z)}")
    st.latex(r"\mathcal K_{Q,\rm reg}^\theta(t)=A\,G'_\theta(t)+B\,G_\theta(t),\quad t\geq0")
    m, A, B = memory_coefficients(angle)
    st.caption(f"m = {m:.6f}, A = {A:.6f}, B = {B:.6f}. The coordinate kernel plot excludes the local contact term.")
    compare_velocity = st.checkbox("Compare with velocity feedback and the hidden response", key="compare_velocity")
    st.plotly_chart(memory_figure(angle, times, compare_velocity=compare_velocity), use_container_width=True, key="memory_plot")
    if compare_velocity:
        st.latex(r"D_{\rm eff}^\theta(z)=z^2+s^2z+c^2+z\,\widetilde\Gamma_{\rm fb}^\theta(z),\quad \widetilde\Gamma_{\rm fb}^\theta=-\frac{D_{QH}^\theta D_{HQ}^\theta}{zD_{HH}^\theta}")
        st.latex(r"\Gamma_{\rm fb}^\theta(t)=-c^2+(1+c^4)G'_\theta(t)+c^2(1+s^2)G_\theta(t),\quad t\geq0")
        st.caption("This convention retains the bare stiffness and local damping. At interior angles the feedback "
                   "kernel can have a constant tail. A nonzero Q(0) adds an initial-slip term.")
    st.caption("With this velocity convention, the feedback kernel is exp(−t) at 0° and cos t at 90°.")

with st.expander("Single bath and data export"):
    st.write("A single scalar noise source acts along the original Y direction. Rotation projects the same "
             "source onto Q and H, so the forcing covariance has rank one for nonzero noise amplitude.")
    st.latex(r"\mathcal R_\theta=\tfrac12(s\dot Q+c\dot H)^2,\qquad \boldsymbol\eta_\theta=\sigma\begin{pmatrix}s\\c\end{pmatrix}\xi,\quad\langle\xi(t)\xi(t')\rangle=\delta(t-t')")
    st.latex(r"\langle\boldsymbol\eta_\theta(t)\boldsymbol\eta_\theta(t')^T\rangle=\sigma^2\begin{pmatrix}s^2&sc\\sc&c^2\end{pmatrix}\delta(t-t')")
    st.latex(r"\widetilde\eta_{\rm eff}=\sigma\left[s-c\frac{D_{QH}^\theta}{D_{HH}^\theta}\right]\widetilde\xi=\sigma\frac{sz^2+cz+s}{z^2+c^2z+s^2}\widetilde\xi")
    st.caption("Download the time samples for the hidden response, its derivative, and both kernels at this angle.")
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(["theta_deg", "t", "G_hidden", "dG_hidden_dt", "K_coordinate_regular", "Gamma_velocity_feedback"])
    writer.writerows(zip(np.full(times.shape, angle), times, green(times, angle), green_derivative(times, angle),
                         coordinate_memory(times, angle), velocity_memory(times, angle)))
    st.download_button("Download curves (CSV)", buffer.getvalue(),
                       file_name=f"pre_ou_theta_{angle:.8f}.csv", mime="text/csv")
