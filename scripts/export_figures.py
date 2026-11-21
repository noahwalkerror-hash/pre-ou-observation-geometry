"""Regenerate the scientific figures in docs/ from the benchmark model."""

from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from pre_ou.model import (  # noqa: E402
    CRITICAL_DEG, full_system_poles, green, hidden_poles, velocity_memory,
)


def plot_overview(output):
    t = np.linspace(0, 15, 1201)
    cases = [
        (0.0, "0°", "#955523", ":", "o"),
        (CRITICAL_DEG, r"$\theta_c$ ≈ 24.4698°", "#12618b", "-", "D"),
        (45.0, "45°", "#168167", "--", "s"),
        (90.0, "90°", "#8b4283", "-.", "^"),
    ]
    fig, (poles_ax, green_ax, kernel_ax) = plt.subplots(
        1, 3, figsize=(13, 4.6), layout="constrained",
        gridspec_kw={"width_ratios": [0.87, 1, 1]},
    )
    angles = np.sort(np.r_[np.linspace(0, 90, 1201), CRITICAL_DEG])
    roots = np.array([hidden_poles(angle) for angle in angles])
    for branch in roots.T:
        poles_ax.plot(branch.real, branch.imag, color="#b9c4cb", lw=1.7, zorder=1)

    legend = []
    for angle, label, color, style, marker in cases:
        roots = hidden_poles(angle)
        poles_ax.scatter(roots.real, roots.imag, marker=marker, s=70,
                         facecolor="white", edgecolor=color, linewidth=2, zorder=3)
        green_ax.plot(t, green(t, angle), color=color, ls=style, lw=2)
        kernel_ax.plot(t, velocity_memory(t, angle), color=color, ls=style, lw=2)
        legend.append(Line2D([], [], label=label, color=color, ls=style, lw=2,
                             marker=marker, markerfacecolor="white"))

    fixed = full_system_poles()
    poles_ax.scatter(fixed.real, fixed.imag, marker="x", color="#232d38", s=40, zorder=4)
    legend.append(Line2D([], [], label="Full-system poles", marker="x",
                         markersize=7, ls="none", color="#232d38"))
    poles_ax.set(title="Laplace poles", xlabel=r"Re $z$", ylabel=r"Im $z$",
                 xlim=(-1.3, 0.3), ylim=(-1.5, 1.5))
    poles_ax.set_aspect("equal")
    poles_ax.set_xticks([-1, -0.5, 0])
    green_ax.set(title="Hidden Green function", ylabel=r"$G_\theta(t)$")
    kernel_ax.set(title="Velocity memory kernel", ylabel=r"$\Gamma_{\rm fb}(t)$")
    for ax in [green_ax, kernel_ax]:
        ax.set(xlabel="Dimensionless time $t$", xlim=(0, t[-1]), ylim=(-1.1, 1.1))
    for ax in [poles_ax, green_ax, kernel_ax]:
        ax.axhline(0, color="#9ba7b0", lw=0.7, zorder=0)
    fig.legend(handles=legend, ncols=len(legend), loc="outside lower center", frameon=False)
    fig.savefig(output / "benchmark-overview.png", dpi=180)
    plt.close(fig)


def plot_limits(output):
    fig, (critical_ax, zero_ax, right_ax) = plt.subplots(
        1, 3, figsize=(13, 4.2), layout="constrained",
    )
    t = np.linspace(0, 15, 1501)
    offsets = np.geomspace(1e-6, 1.0, 37)
    for response, color, label in [
        (green, "#12618b", r"$G_\theta$"),
        (velocity_memory, "#8b4283", r"$\Gamma_{\rm fb}$"),
    ]:
        critical = response(t, CRITICAL_DEG)
        # Show the largest deviation over the time grid and both sides of the double root.
        error = [max(np.max(np.abs(response(t, CRITICAL_DEG + sign * step) - critical))
                     for sign in (-1, 1)) for step in offsets]
        critical_ax.loglog(offsets, error, lw=2, color=color, label=label)
    critical_ax.set(xlabel=r"Angular offset $|\theta-\theta_c|$ (degrees)",
                    ylabel=r"Max. absolute deviation on $0 \leq t \leq 15$")
    critical_ax.legend(loc="lower center", ncols=2, bbox_to_anchor=(0.5, 1.0), frameon=False)
    critical_ax.set_title("Convergence to the critical response", pad=32)
    for ax, angle, green_label, kernel_label in [
        (zero_ax, 0, r"$G=1-e^{-t}$", r"$\Gamma_{\rm fb}=e^{-t}$"),
        (right_ax, 90, r"$G=\sin t$", r"$\Gamma_{\rm fb}=\cos t$"),
    ]:
        ax.plot(t, green(t, angle), color="#12618b", label=green_label, lw=2)
        ax.plot(t, velocity_memory(t, angle), color="#8b4283", ls="--", label=kernel_label, lw=2)
        ax.set(xlabel="Dimensionless time $t$", xlim=(0, t[-1]))
        ax.axhline(0, color="#9ba7b0", lw=0.7, zorder=0)
        ax.legend(loc="lower center", ncols=2, bbox_to_anchor=(0.5, 1.0), frameon=False)
        ax.set_title(f"Endpoint at {angle}°", pad=32)
    fig.savefig(output / "critical-detail.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 13, "axes.titlepad": 10,
                         "axes.spines.top": False, "axes.spines.right": False})
    docs = ROOT / "docs"
    docs.mkdir(exist_ok=True)
    plot_overview(docs)
    plot_limits(docs)
    print("Exported docs/benchmark-overview.png and docs/critical-detail.png")
