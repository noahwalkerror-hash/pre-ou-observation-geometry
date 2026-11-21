"""Plotly figures for observation geometry; no numerical model duplication."""
from __future__ import annotations

import numpy as np
import plotly.graph_objects as go

from .model import CRITICAL_DEG, coordinate_memory, full_system_poles, green, green_derivative, hidden_poles, velocity_memory

BLUE = "#1761B8"
RED = "#C64E43"
GREEN = "#16836B"
INK = "#213047"


def _style(fig: go.Figure, *, height: int = 340) -> go.Figure:
    fig.update_layout(
        template="plotly_white", height=height, margin=dict(l=40, r=20, t=30, b=45),
        font=dict(family="Arial, sans-serif", color=INK, size=12),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0, font=dict(size=9)),
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="#FAFCFF", hovermode="closest",
    )
    fig.update_xaxes(showline=True, linecolor="#D2DBE6", gridcolor="#E7EDF5", zerolinecolor="#B7C5D7")
    fig.update_yaxes(showline=True, linecolor="#D2DBE6", gridcolor="#E7EDF5", zerolinecolor="#B7C5D7")
    return fig


def pole_figure(theta_deg: float) -> go.Figure:
    fig = go.Figure()
    angles = np.sort(np.r_[np.linspace(0, 90, 721), CRITICAL_DEG])
    branches = np.array([hidden_poles(a) for a in angles])
    for i in range(2):
        fig.add_trace(go.Scatter(
            x=branches[:, i].real, y=branches[:, i].imag, mode="lines",
            line=dict(color="#B4C2D3", width=2), name="Hidden locus", legendgroup="locus", showlegend=i == 0,
            customdata=angles, hovertemplate="θ=%{customdata:.5f}°<br>z=%{x:.6f} + %{y:.6f}i<extra></extra>",
        ))
    full = full_system_poles()
    fig.add_trace(go.Scatter(
        x=full.real, y=full.imag, mode="markers", name="Full system",
        marker=dict(symbol="x", size=11, color=RED, line=dict(width=2)),
        hovertemplate="Full system pole<br>z=%{x:.7f} + %{y:.7f}i<extra></extra>",
    ))
    crit = hidden_poles(CRITICAL_DEG)[0]
    fig.add_trace(go.Scatter(
        x=[crit.real], y=[0], mode="markers", name="Critical",
        marker=dict(symbol="diamond-open", size=13, color=GREEN, line=dict(width=2)),
        hovertemplate=f"θc={CRITICAL_DEG:.10f}°<br>double pole<extra></extra>",
    ))
    poles = hidden_poles(theta_deg)
    fig.add_trace(go.Scatter(
        x=poles.real, y=poles.imag, mode="markers", name="Hidden poles",
        marker=dict(symbol="circle", size=12, color=BLUE, line=dict(width=2, color="white")),
        hovertemplate="Hidden pole<br>z=%{x:.8f} + %{y:.8f}i<extra></extra>",
    ))
    fig.update_xaxes(title_text="Re z", range=[-1.15, .25])
    fig.update_yaxes(title_text="Im z", range=[-1.5, 1.5])
    return _style(fig)


def green_figure(theta_deg: float, times: np.ndarray, *, show_derivative: bool = False) -> go.Figure:
    fig = go.Figure()
    fig.add_trace(go.Scatter(
        x=times, y=green(times, theta_deg), mode="lines", name="Gθ(t) · impulse response",
        line=dict(color=BLUE, width=3), hovertemplate="t=%{x:.5g}<br>G=%{y:.7g}<extra></extra>",
    ))
    if show_derivative:
        fig.add_trace(go.Scatter(
            x=times, y=green_derivative(times, theta_deg), mode="lines", name="dGθ/dt · t > 0",
            line=dict(color=GREEN, width=2, dash="dot"),
            hovertemplate="t=%{x:.5g}<br>dG/dt=%{y:.7g}<extra></extra>",
        ))
    fig.add_hline(y=0, line_color="#BBC8D8", line_width=1)
    fig.update_xaxes(title_text="Dimensionless time t", range=[times[0], times[-1]])
    fig.update_yaxes(title_text="Gθ(t)")
    return _style(fig)


def memory_figure(theta_deg: float, times: np.ndarray, *, compare_velocity: bool = False) -> go.Figure:
    fig = go.Figure(go.Scatter(
        x=times, y=velocity_memory(times, theta_deg), mode="lines", name="Velocity memory",
        line=dict(color=GREEN, width=3), hovertemplate="t=%{x:.5g}<br>Γfb=%{y:.7g}<extra></extra>",
    ))
    if compare_velocity:
        fig.add_trace(go.Scatter(
            x=times, y=coordinate_memory(times, theta_deg), mode="lines", name="Coordinate memory",
            line=dict(color=RED, width=2, dash="dash"),
            hovertemplate="t=%{x:.5g}<br>Kreg=%{y:.7g}<extra></extra>",
        ))
        fig.add_trace(go.Scatter(
            x=times, y=green(times, theta_deg), mode="lines", name="Hidden G",
            line=dict(color=BLUE, width=2, dash="dot"),
            hovertemplate="t=%{x:.5g}<br>G=%{y:.7g}<extra></extra>",
        ))
    fig.add_hline(y=0, line_color="#BBC8D8", line_width=1)
    fig.update_xaxes(title_text="Dimensionless time t", range=[times[0], times[-1]])
    fig.update_yaxes(title_text="Kernel / response" if compare_velocity else "Γfb(t)")
    return _style(fig)
