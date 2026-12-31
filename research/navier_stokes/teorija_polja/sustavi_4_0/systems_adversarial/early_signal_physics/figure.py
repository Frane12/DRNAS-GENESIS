"""One panel per physical question. No lines through missing states."""

import json

from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter

from compare import load
from fields import DATA, ROOT

ink = "#132D39"
slate = "#48606C"
rule = "#DFE8E8"
teal = "#007569"
orange = "#BA4A29"
blue = "#26619E"
white = "#FFFFFF"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": slate,
        "ytick.color": ink,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "axes.spines.right": False,
        "axes.edgecolor": rule,
        "font.size": 11,
    }
)


def fmt(x, dp=4):
    return f"{x:.{dp}f}".replace(".", ",").replace("-", "−")


def frame(ax):
    ax.tick_params(length=0, pad=7)
    ax.set_axisbelow(True)
    ax.grid(which="major", axis="x", color=rule, lw=0.85)


def main():
    fig = plt.figure(figsize=(13, 9.3), facecolor=white)
    fig.text(
        0.05,
        0.948,
        "TAYLOR–GREEN    /    PERIODIČKI GALERKIN    /    ν = 0,02",
        fontsize=11,
        color=teal,
        weight="bold",
    )
    fig.text(0.05, 0.891, "Rast usporava dok proizvodnja još raste", fontsize=26, weight="bold")
    fig.text(
        0.05,
        0.852,
        "Četiri različita prijelaza na istim mrežama 32³ i 48³. Crte označuju samo spremljene vremenske raspone.",
        fontsize=12,
        color=slate,
    )
    ax = fig.add_axes([0.267, 0.57, 0.67, 0.242])
    ev = load("original_turns.csv")
    turn = ev[(ev.run == "tg48") & (ev.id == 16) & (ev.direction == "down")].iloc[0]
    anchors = [(1.44, 1.4625), (1.665, 1.6875), (turn.lo, turn.hi), (2.8575, 2.88)]
    colors = [blue, blue, teal, orange]
    for j, (l, r) in enumerate(anchors):
        ax.plot([0.6, 3.2], [3 - j, 3 - j], lw=1, color=rule)
        ax.plot([l, r], [3 - j, 3 - j], lw=9, color=colors[j], solid_capstyle="butt")
        ax.text(
            r + 0.037,
            3 - j,
            fmt(l).rstrip("0") + " – " + fmt(r).rstrip("0"),
            va="center",
            color=colors[j],
            fontsize=11,
            weight="bold",
        )
    ax.set(
        yticks=[3, 2, 1, 0],
        yticklabels=[
            "Vrh omjera  F / D",
            "Najbrži rast  Y",
            "Vrh enstrofije  Z",
            "Vrh proizvodnje  F",
        ],
        xlim=(0.6, 3.32),
        ylim=(-0.42, 3.42),
        xticks=[0.75, 1, 1.5, 2, 2.5, 3],
    )
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: fmt(x, 2).rstrip("0").rstrip(",")))
    ax.set_xlabel("Vrijeme t u jedinicama simulacije", labelpad=7)
    frame(ax)
    fig.add_artist(plt.Line2D([0.05, 0.95], [0.471, 0.471], transform=fig.transFigure, color=rule))
    z = json.loads((DATA / "original.json").read_text())
    a = z["rounded_text_only"][1]
    fig.text(0.05, 0.419, "Što se promijenilo do vrha?", weight="bold", fontsize=15)
    fig.text(0.05, 0.382, "Brzine promjene na 48³  ·  T⁻⁴", color=slate)
    ax = fig.add_axes([0.17, 0.155, 0.275, 0.195])
    vals = [[a["Fp_approx"], a["Dp_approx"]], [turn.Fp, turn.Dp]]
    for j, (v, w) in enumerate(vals):
        for offset, num, col, tag in [(0.15, v, teal, "F′"), (-0.15, w, orange, "D′")]:
            y = 1 - j + offset
            ax.barh(y, num, 0.22, color=col)
            ax.text(
                num + 0.0013,
                y,
                tag + "  " + fmt(num, 5),
                va="center",
                color=col,
                fontsize=10,
                weight="bold",
            )
    ax.set(
        yticks=[1, 0],
        yticklabels=["t = 1,665 *", "t = 2,7225"],
        xlim=(0, 0.062),
        xticks=[0, 0.02, 0.04, 0.06],
    )
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: fmt(x, 2)))
    frame(ax)
    fig.text(0.53, 0.419, "Zašto potrošnja i dalje raste?", weight="bold", fontsize=15)
    fig.text(0.53, 0.382, "D′ na 48³ pri t = 2,7225  ·  T⁻⁴", color=slate)
    fig.text(0.53, 0.286, fmt(z["tg48"]["Dp_scale"], 6), color=orange, weight="bold", fontsize=22)
    fig.text(0.755, 0.286, fmt(z["tg48"]["Dp_Z"], 6), color=blue, weight="bold", fontsize=22)
    fig.text(0.53, 0.244, "skraćivanje skale", color=orange, fontsize=11)
    fig.text(0.755, 0.244, "rast enstrofije", color=blue, fontsize=11)
    fig.text(
        0.53,
        0.174,
        "U tom uzorku gotovo cijeli D′ dolazi iz promjene skale.\nU samom vrhu doprinos rasta Z jednak je nuli.",
        color=ink,
        fontsize=11,
        linespacing=1.6,
    )
    fig.text(
        0.05,
        0.057,
        "* Vrijednosti za 1,665 približne su zbog zaokruženih ulaznih podataka. U ovom intervalu nedostaju lokalna polja tlaka.",
        fontsize=10,
        color=slate,
    )
    fig.savefig(ROOT / "taylor.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
