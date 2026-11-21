"""Rebuild deterministic scientific figures from the numerical model."""

import os
from pathlib import Path
import sys

os.environ.setdefault("MPLCONFIGDIR", "/tmp/pre-ou-matplotlib")
os.environ.setdefault("XDG_CACHE_HOME", "/tmp/pre-ou-cache")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from pre_ou.model import (  # noqa: E402
    CRITICAL_DEG, full_system_poles, green, hidden_poles, velocity_memory,
)


def main():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "figure.facecolor": "#fafaf7"})
    output = ROOT / "docs"
    output.mkdir(exist_ok=True)
    angles = [0, 24.27, CRITICAL_DEG, 45, 90]
    colors = ["#537a71", "#b17b34", "#c4473c", "#426bb3", "#8955a6"]
    labels = ["0 deg", "24.27 deg", "critical (24.46980052 deg)", "45 deg", "90 deg"]
    t = np.linspace(0, 20, 1601)
    roots = np.array([hidden_poles(th) for th in np.linspace(0, 90, 1201)])
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.9), constrained_layout=True)
    ax = axes[0]
    for branch in roots.T:
        ax.plot(branch.real, branch.imag, color="#c5c9cd", lw=2, zorder=1)
    for angle, color, label in zip(angles, colors, labels):
        r = hidden_poles(angle)
        ax.scatter(r.real, r.imag, color=color, s=55, label=label, zorder=3)
    full = full_system_poles()
    ax.scatter(full.real, full.imag, marker="x", color="#262e38", s=75,
               label="full system (fixed)", zorder=4)
    ax.axvline(0, color="#bbb", lw=.8)
    ax.axhline(0, color="#bbb", lw=.8)
    ax.set(xlabel="Re z", ylabel="Im z", title="Hidden poles move; full-system poles stay fixed",
           xlim=(-1.12, .12), ylim=(-1.5, 1.5))
    ax.legend(fontsize=8, loc="upper left")
    ax = axes[1]
    for angle, color, label in zip(angles, colors, labels):
        ax.plot(t, green(t, angle), color=color, label=label,
                ls="--" if angle == 24.27 else "-")
    ax.axhline(0, color="#bbb", lw=.8)
    ax.set(xlabel="Dimensionless time t", ylabel="G(t)",
           title="Causal hidden impulse response (t >= 0)")
    ax.legend(fontsize=8, loc="upper right")
    fig.suptitle("Fixed single-bath PRE / OU benchmark", fontsize=16)
    fig.savefig(output / "benchmark-overview.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3), constrained_layout=True)
    t = np.linspace(0, 15, 1201)
    for angle, color, label in zip([24.27, CRITICAL_DEG, 24.67],
                                  ["#b17b34", "#c4473c", "#426bb3"],
                                  ["24.27: overdamped", "exact critical", "24.67: underdamped"]):
        axes[0].plot(t, green(t, angle), label=label, color=color)
    axes[0].set(title="Continuous through the critical angle", xlabel="t", ylabel="G(t)")
    axes[0].legend(fontsize=8)
    for ax, angle in zip(axes[1:], [0, 90]):
        ax.plot(t, green(t, angle), label="hidden G(t)", color="#426bb3")
        ax.plot(t, velocity_memory(t, angle), label="velocity memory Gamma_fb(t)",
                color="#c4473c", ls="--")
        ax.set(title=f"{angle} deg: Green function vs memory", xlabel="t")
        ax.axhline(0, color="#bbb", lw=.8)
        ax.legend(fontsize=8)
    fig.suptitle("Different objects, one fixed bath", fontsize=16)
    fig.savefig(output / "critical-detail.png", dpi=180)
    plt.close(fig)
    print("Exported docs/benchmark-overview.png and docs/critical-detail.png")


if __name__ == "__main__":
    main()
