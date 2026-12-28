"""Render only the sampled periodic data and piecewise-linear quadratures."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid

ink = "#172d3d"
plt.rcParams.update(
    {
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "font.size": 10,
    }
)
fig, axes = plt.subplots(1, 3, figsize=(13, 4.6))
fig.subplots_adjust(top=0.72, bottom=0.22, left=0.065, right=0.969, wspace=0.31)
fig.text(
    0.04, 0.9, "Which positive episode survives refinement?", fontsize=19, weight="bold"
)
fig.text(
    0.04,
    0.83,
    "Periodic Galerkin evolution     /     ν = 0.001     /     gate multiplier 1     /     dt = 0.005",
    fontsize=11,
)
for ax, title in zip(
    axes,
    ["Original 895  ·  rate", "Perturbed 895  ·  rate", "Perturbed 895  ·  integral"],
    strict=True,
):
    ax.set_title(title, fontsize=12, weight="bold", loc="left", pad=12)
    ax.grid(axis="y", color="#dbe4e9")
    ax.axhline(0, color=ink, lw=1)
    ax.set_xlabel("Time")
    ax.tick_params(length=0, pad=6)
    ax.set_axisbelow(True)
for n, color, marker in [
    (48, "#bb5c20", "s"),
    (64, "#3f72aa", "^"),
    (96, "#007e69", "o"),
]:
    orig = "replay_895.json" if n == 48 else f"replay_895_{n}_0.005.json"
    for i, name in enumerate((orig, f"blend_{n}_0.005.json")):
        rows = json.loads(Path(name).read_text())["rows"]
        t = np.array([r["t"] for r in rows])
        y = np.array([r["split"]["1.0"]["rate"] for r in rows]) * 1e6
        style = {
            "color": color,
            "marker": marker,
            "ms": 4,
            "lw": 1.6,
            "label": f"N{n}",
            "mfc": "white" if n != 96 else color,
        }
        axes[i].plot(t[t <= 0.18], y[t <= 0.18], **style)
        if i == 1:
            axes[2].plot(t, cumulative_trapezoid(y, t, initial=0), **style)
for ax in axes[:2]:
    ax.set(
        xlim=(-0.003, 0.183),
        xticks=[0, 0.03, 0.06, 0.09, 0.12, 0.15, 0.18],
        ylabel="Rate  ×  10⁶",
    )
axes[0].set_ylim(-46, 440)
axes[1].set_ylim(-250, 336)
axes[2].set(
    xlim=(-0.004, 0.305),
    xticks=[0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3],
    ylabel="Cumulative R  ×  10⁶",
)
fig.legend(
    *axes[0].get_legend_handles_labels(),
    loc="upper right",
    bbox_to_anchor=(0.975, 0.956),
    frameon=False,
    ncol=3,
)
fig.text(
    0.04,
    0.04,
    "Rate panels show the first 0.18 time units. The integral covers the full window. Perturbation adds 0.01 times field 1 before normalization.",
    fontsize=10,
)
fig.savefig("episodes.png", dpi=145)
