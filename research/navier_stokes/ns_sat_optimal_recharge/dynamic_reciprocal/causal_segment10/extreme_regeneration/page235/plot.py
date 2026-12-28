"""Draw the seed 35 rate and signed threshold comparison from numerical rows."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from experiment import FACTORS, totals


def load(name):
    return json.loads(Path(name).read_text())


def rate(row, c):
    return row["flux"] - 0.75 * row["ang"] - row["split"][str(c)]["low"]


ink = "#172c3a"
green = "#08786e"
rust = "#c5522e"
blue = "#356bab"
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
fig, axes = plt.subplots(1, 3, figsize=(14, 4.7))
fig.subplots_adjust(left=0.055, right=0.975, bottom=0.22, top=0.69, wspace=0.31)
fig.text(
    0.032,
    0.90,
    "Seed 35   /   Positive production and the full split cost",
    fontsize=18,
    weight="bold",
)
fig.text(
    0.032,
    0.825,
    "Unforced periodic Galerkin evolution     •     ν = 0.001     •     page 235 definition     •     normalized volume",
    fontsize=11,
)
for ax, title in zip(
    axes,
    ("Original window  ·  c = 1", "Thresholds at T = 0.02", "Continuation  ·  c = 1"),
    strict=True,
):
    ax.set_title(title, loc="left", pad=16, weight="bold", size=12)
    ax.grid(axis="y", color="#d9e3e7")
    ax.tick_params(length=0, pad=6)
    ax.set_axisbelow(True)
a, b, c = axes
r = load("conservative.json")["rows"]
large = load("n128_h1_m180.json")
short = [x for x in large if x["t"] <= 0.02]
a.plot(
    [x["t"] for x in short],
    [rate(x, 1.0) * 1000 for x in short],
    color=green,
    lw=2.5,
    label="N128 / M180",
)
a.plot(
    [x["t"] for x in r],
    [rate(x, 1.0) * 1000 for x in r],
    color=rust,
    mfc="white",
    marker="o",
    ms=5,
    ls="none",
    label="N36 / M96",
)
a.set(
    xlabel="Time",
    ylabel="Rate  ×  10³",
    ylim=(0, 1.52),
    xticks=[0, 0.005, 0.01, 0.015, 0.02],
)
a.legend(frameon=False, loc="lower right")
x = np.arange(5)
data = [totals(short, m) for m in FACTORS]
b.bar(x - 0.17, [s["R"] * 1e6 for s in data], 0.34, color=green, label="R")
b.bar(
    x + 0.17,
    [s["signed_cost"] * 1e6 for s in data],
    0.34,
    color=rust,
    label="Signed cost",
)
b.axhline(0, color=ink, lw=0.8)
b.axhline(data[0]["total"] * 1e6, color=ink, lw=1.5, ls="--", label="Sum")
b.set(xlabel="Threshold factor", ylabel="Integral  ×  10⁶", ylim=(-42, 74))
b.set_xticks(x, ["¼", "½", "1", "2", "4"])
b.legend(
    loc="upper left",
    ncol=3,
    fontsize=9,
    frameon=False,
    columnspacing=0.8,
    handlelength=1.3,
)
for n, m, color, marker in (
    (128, 180, green, "o"),
    (96, 128, blue, "s"),
    (64, 90, rust, "^"),
):
    rows = load(f"n{n}_h1_m{m}.json")
    c.plot(
        [x["t"] for x in rows],
        [rate(x, 1.0) * 1000 for x in rows],
        marker=marker,
        markevery=1 if n == 128 else 2,
        ms=4,
        color=color,
        mfc="white",
        lw=1.5 if n == 128 else 0,
        label=f"N{n}",
    )
c.set(xlabel="Time", ylabel="Rate  ×  10³", ylim=(0, 12.5), xlim=(-0.02, 0.78))
c.legend(loc="lower right", frameon=False)
fig.text(
    0.032,
    0.035,
    "The two bars sum to the same value at each threshold. Curves stop at the last sampled state before the spectral tail limit.",
    fontsize=10,
)
fig.savefig("seed35.png", dpi=145)
