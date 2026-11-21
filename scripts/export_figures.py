"""Regenerate the scientific figures in docs/ from the benchmark model."""

from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from pre_ou.model import (  # noqa: E402
    CRITICAL_DEG, full_system_poles, green, green_derivative, hidden_poles, velocity_memory,
)


def plot_overview(output):
    theta = 45.0
    t = np.linspace(0, 20, 1201)
    fig, (poles_ax, response_ax) = plt.subplots(
        1, 2, figsize=(10.5, 4.8), layout="constrained",
        gridspec_kw={"width_ratios": [1, 1.45]},
    )
    angles = np.sort(np.r_[np.linspace(0, 90, 1201), CRITICAL_DEG])
    locus = np.array([hidden_poles(angle) for angle in angles])
    for index, branch in enumerate(locus.T):
        poles_ax.plot(branch.real, branch.imag, color="#9aabb6", lw=2,
                      label="Hidden pole locus" if index == 0 else None)
    poles = hidden_poles(theta)
    poles_ax.scatter(poles.real, poles.imag, color="#1761b8", s=56, zorder=3,
                     label="Hidden poles at 45°")
    fixed = full_system_poles()
    poles_ax.scatter(fixed.real, fixed.imag, color="#c64e43", marker="x", s=55,
                     linewidth=2, zorder=3, label="Full-system poles")
    poles_ax.set(title="Laplace poles", xlabel=r"Re $z$", ylabel=r"Im $z$",
                 xlim=(-1.1, 0.15), ylim=(-1.5, 1.5))
    poles_ax.set_aspect("equal")
    poles_ax.set_xticks([-1, -0.5, 0])

    response_ax.plot(t, green(t, theta), color="#1761b8", lw=2.4,
                     label=r"Green function $G$")
    response_ax.plot(t, velocity_memory(t, theta), color="#16836b", lw=2.4, ls="--",
                     label=r"Memory kernel $\Gamma_{\rm fb}$")
    response_ax.plot(t, green_derivative(t, theta), color="#c64e43", lw=2.4, ls=":",
                     label=r"$dG/dt$")
    response_ax.set(title="Time response at 45°", xlabel="Dimensionless time $t$",
                    ylabel="Amplitude", xlim=(0, t[-1]))
    for ax in [poles_ax, response_ax]:
        ax.axhline(0, color="#9ba7b0", lw=0.7, zorder=0)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), frameon=False,
                  ncols=1 if ax is poles_ax else 2, fontsize=10)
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
