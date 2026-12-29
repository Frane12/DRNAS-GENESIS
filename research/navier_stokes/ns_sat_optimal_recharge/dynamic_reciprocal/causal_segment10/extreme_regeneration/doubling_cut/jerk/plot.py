"""One figure from the signed prefix table."""

import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

HERE = Path(__file__).resolve().parent
with (HERE / "prefixes.csv").open() as fp:
    rows = [
        r
        for r in csv.DictReader(fp)
        if r["series"] == "N320-primary-480" and r["rule"] == "simpson"
    ]


def values(k):
    return np.array([float(r[k]) for r in rows])


t = values("t")
ink, grey, red, green, blue, gold = (
    "#152C41",
    "#4D6376",
    "#B74332",
    "#087461",
    "#3657B6",
    "#A15D00",
)
mpl.rcParams.update(
    {
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": grey,
        "xtick.color": grey,
        "ytick.color": grey,
        "axes.titleweight": "bold",
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.top": False,
        "axes.spines.bottom": False,
        "axes.titlecolor": ink,
        "axes.titlesize": 12,
        "axes.titlepad": 10,
    }
)
fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6))
fig.subplots_adjust(
    left=0.072, right=0.97, top=0.826, bottom=0.133, wspace=0.17, hspace=0.61
)
fig.text(0.072, 0.935, "Povrat iz trzaja i rad do istog reza", size=21, weight="bold")
fig.text(
    0.072,
    0.895,
    "Prvo periodičko udvostručenje   /   N320   /   prostorna kvadratura 480   /   Simpson   /   15 spremljenih vremena",
    color=grey,
    size=11,
)


def draw(ax, title, series, factor=1):
    ax.set_title(title, loc="left")
    ax.grid(axis="y", color="#E3EAF0")
    ax.axhline(0, color="#A1B3C0", lw=0.9)
    for k, label, c, mode in series:
        a = values(k) if isinstance(k, str) else k
        if mode == "x":
            ax.plot(t, a * factor, "x", color=c, label=label, ms=6, mew=1.5)
        else:
            ax.plot(t, a * factor, mode, color=c, label=label, lw=2, marker="o", ms=3)
    ax.set_xticks(np.arange(7) / 100)
    ax.xaxis.set_major_formatter(
        FuncFormatter(lambda x, i: f"{x:.2f}".replace(".", ","))
    )
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x, i: f"{x:g}".replace(".", ",")))
    ax.tick_params(length=0, pad=6)
    ax.set_xlim(-0.0008, 0.062)
    ax.margins(y=0.1)
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(-0.01, -0.14),
        borderaxespad=0,
        frameon=False,
        ncol=3,
        fontsize=9.7,
        columnspacing=1.15,
        handlelength=1.85,
    )


draw(
    axes[0, 0],
    "A    Potpisani članovi JF2",
    [
        ("int_JV", r"$\int W_0\langle J,V_F\rangle$", blue, "-"),
        ("int_minus_Q", r"$-\mathcal{Q}$", red, "-"),
        ("int_minus_2conv", r"$-2\int W_0 C_v$", green, "-"),
        ("end", r"$W_0 A_F$", grey, "--"),
        ("int_M", r"$\int W_0 M_{\rm time}$", gold, "--"),
        ("int_minus_v", r"$-\int w v_F$", ink, "--"),
    ],
)
draw(
    axes[0, 1],
    "B    Povrat i veličina kvadrata",
    [
        ("recharge", r"$\mathcal{P}$", blue, "-"),
        (-values("int_minus_Q"), r"$\mathcal{Q}$", red, "-"),
        (
            values("recharge") + values("int_minus_Q"),
            r"$\mathcal{P}-\mathcal{Q}$",
            green,
            "-",
        ),
    ],
)
draw(
    axes[1, 0],
    "C    Preostali materijalni rad",
    [
        ("Gamma_storage", "iz pohrane", ink, "-"),
        ("Gamma_JF2", "iz JF2", red, "--"),
        ("I_R", r"$I_R$ iz gustoće", green, "x"),
    ],
)
draw(
    axes[1, 1],
    r"D    Toplinski rad u jedinicama $10^{-38}\,\nu^2$",
    [
        ("Gram", "Gramov član", blue, "-"),
        ("feedback", "povratna sila", red, "-"),
        ("W_in", "početni rub", grey, "--"),
        ("W_JF4", "zbroj JF4", green, "-"),
        ("W_direct", "iz polja", ink, "x"),
    ],
    1e38,
)
fig.text(
    0.072,
    0.017,
    "Vodoravne osi prikazuju vrijeme reza T. Crte povezuju spremljene uzorke. U panelu C svi su uzorci na rekordu.",
    color=grey,
    fontsize=10,
)
fig.savefig(HERE / "recharge.png", dpi=160, facecolor="white")
