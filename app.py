"""Explore the hidden response of a fixed, single-bath PRE/OU model."""
from __future__ import annotations

import csv
import io

import numpy as np
import streamlit as st

from pre_ou.derivation import render_derivation
from pre_ou.equations import current_angle_equations
from pre_ou.figures import green_figure, pole_figure
from pre_ou.observation_frame import observation_frame
from pre_ou.model import (
    CRITICAL_DEG, coordinate_memory, green, green_derivative, hidden_poles,
    parameters, velocity_memory,
)

st.set_page_config(page_title="Single-bath PRE/OU benchmark", page_icon="∠", layout="wide")
st.markdown("""
<style>
.block-container {padding: 2.5rem clamp(1rem, 2.5vw, 3.5rem) 2rem; max-width: 1450px;}
h1 {font-size: 2.1rem !important; letter-spacing: -.025em;}
h2 {font-size: 1.4rem !important;}
h3 {font-size: 1.05rem !important;}
[data-testid="stMetricValue"] {font-size: 1.05rem;}
[data-testid="stLatex"] {max-width: 100%; overflow-x: auto;}
.st-key-response_panels [data-testid="stHorizontalBlock"] {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(min(100%, 220px), 1fr));
}
.st-key-response_panels [data-testid="stColumn"] {width: 100%; min-width: 0;}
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
    with st.container(key="angle_control"):
        angle = st.slider("Angle θ (degrees)", 0.0, 90.0, step=0.01, format="%.6f°", key="theta_deg")
    presets = st.columns(3)
    for col, value in zip(presets, [0.0, 45.0, 90.0]):
        col.button(f"{value:g}°", key=f"preset_{int(value)}", on_click=set_angle,
                   args=(value,), width="stretch")
    st.button("Exact critical angle", key="critical_preset", on_click=set_angle,
              args=(CRITICAL_DEG,), width="stretch")
    st.caption(f"θc = arcsin(√2 − 1) ≈ {CRITICAL_DEG:.8f}°")
    observation_frame(key="observation_frame", data={"angle": angle})
    st.divider()
    st.subheader("Time response")
    tmax = st.slider("Time window", 5, 100, 20, step=5, key="tmax")
    show_memory = st.checkbox("Show memory kernel and dG/dt", key="show_memory")

p = parameters(angle)
times = np.linspace(0, float(tmax), 1801)
st.title("Single-bath PRE/OU benchmark")
st.write("The reference model is the dimensionless OU Lagrangian at θ = 0°. Both masses, the spring constant, "
         "the velocity coupling, the bath damping and the noise amplitude are set to one. "
         "The slider rotates the observed coordinate q while the single bath stays fixed along y.")
with st.container(key="response_panels"):
    pole_panel, green_panel = st.columns(2)
with pole_panel:
    st.subheader("Laplace poles")
    st.plotly_chart(pole_figure(angle), width="stretch", key="poles_plot")
    roots = hidden_poles(angle)
    st.caption("Hidden poles  " + ",  ".join(f"{r.real:.4f}{r.imag:+.4f}i" for r in roots))
with green_panel:
    st.subheader("Green’s function and memory kernel" if show_memory else "Causal Green’s function")
    st.plotly_chart(green_figure(angle, times, show_memory=show_memory),
                    width="stretch", key="green_plot")
    st.caption("G gives the displacement of h after a unit impulse with q held fixed."
               + (" Γfb weights past velocities of q." if show_memory else ""))

current_angle_equations(angle)

with st.sidebar:
    st.divider()
    st.subheader("Hidden dynamics")
    first, second = st.columns(2)
    first.metric("sin θ", f"{p.s:.6f}")
    second.metric("cos θ", f"{p.c:.6f}")
    first.metric("Discriminant Δ", f"{p.discriminant:+.6g}")
    second.metric("Hidden damping", REGIME_LABELS[p.regime])
    if p.regime == "critical":
        st.success("Exact critical angle. The hidden poles coincide at −(√2 − 1). "
                   "The repeated-root response is G(t) = t exp[−(√2 − 1)t] for t ≥ 0.")
    elif angle == 0.0:
        st.info("At 0°, the zero pole gives G(t) = 1 − exp(−t). The velocity memory kernel is exp(−t) for t ≥ 0.")
    elif angle == 90.0:
        st.info("At 90°, G(t) = sin t. The velocity memory kernel and G′(t) both equal cos t for t > 0.")

st.header("Derivation")
render_derivation(angle)

buffer = io.StringIO()
writer = csv.writer(buffer)
writer.writerow(["theta_deg", "t", "G_hidden", "dG_hidden_dt", "K_coordinate_regular", "Gamma_velocity_feedback"])
writer.writerows(zip(np.full(times.shape, angle), times, green(times, angle), green_derivative(times, angle),
                     coordinate_memory(times, angle), velocity_memory(times, angle)))
st.download_button("Download curves (CSV)", buffer.getvalue(),
                   file_name=f"pre_ou_theta_{angle:.8f}.csv", mime="text/csv")
