"""Generate manuscript figures from the public result tables."""

from common import *
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt

mpl.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#A6B4BE",
        "axes.labelcolor": "#183449",
        "text.color": "#183449",
        "xtick.color": "#183449",
        "ytick.color": "#183449",
        "pdf.fonttype": 42,
    }
)


def read(key):
    return json.loads((OUT / (key + ".json")).read_text())


teal, red, navy = "#00766e", "#be4d24", "#183449"


def finish(fig, name):
    for ax in fig.axes:
        ax.grid(axis="y", color="#d9e3e7", lw=0.6)
    fig.savefig(
        name + ".pdf",
        bbox_inches="tight",
        pad_inches=0.05,
        metadata={"CreationDate": None},
    )
    plt.close(fig)


fig, axes = plt.subplots(1, 2, figsize=(6.3, 1.95), layout="constrained")
for label, ax in zip(["PDF", "NEMESIS"], axes):
    for sign, c in zip(["+", "-"], [teal, red]):
        rows = read(label + sign + "_space")["rows"]
        ax.plot(
            [r["t"] for r in rows],
            [r["Z"] - rows[0]["Z"] for r in rows],
            label=label + " " + sign,
            c=c,
            lw=2,
        )
    ax.set_xlabel("vrijeme")
    ax.axhline(0, color=navy, lw=0.6)
    ax.legend(loc="upper left", frameon=False, fontsize=8)
axes[0].set_ylabel("Z(t) − Z(0)")
finish(fig, "phase")

fig, axes = plt.subplots(1, 2, figsize=(6.3, 2.1), layout="constrained")
a = read("dyadic")["N320-primary"]["shells"]
k = np.arange(len(a))
for i, (key, txt, c) in enumerate(
    [("inherited", "staro", navy), ("fresh", "novo", teal), ("cross", "križno", red)]
):
    axes[0].bar(k + (i - 1) * 0.25, [r[key] for r in a], 0.25, color=c, label=txt)
axes[0].set_xticks(k, [str(r["q"]) for r in a])
axes[0].axhline(0, color=navy, lw=0.6)
axes[0].set_xlabel("donji rub pojasa")
axes[0].legend(frameon=False, fontsize=8)
rows = read("transition")["N320-primary"]["samples"]
ax = axes[1]
ax.plot([r["t"] for r in rows], [r["V"] for r in rows], color=teal, marker="o", ms=3)
ax.set_xlabel("vrijeme")
ax.set_ylabel(r"$\nu^2\mathcal{V}_B$")
finish(fig, "transfer")
fig, axes = plt.subplots(1, 2, figsize=(6.3, 2.05), layout="constrained")
a = read("return_spectrum")["rows"]
t = [r["t"] for r in a]
ax = axes[0]
ax.plot(t, [r["Z"] for r in a], color=teal, label="Z")
ax.plot(t, [r["M"] for r in a], color=red, ls="--", label="M")
ax.set_xlabel("vrijeme")
ax.legend(frameon=False)
ax = axes[1]
vals = read("return_ledger")
for tag, c in [("control", teal), ("shift", red)]:
    ax.plot(
        [0.02, 0.04, 0.08],
        [
            vals[tag + str(i)]["last"]["JF2"] - vals[tag + str(i)]["last"]["direct"]
            for i in [1, 2, 4]
        ],
        marker="o",
        label="pomak " + ("A" if tag == "control" else "B"),
        color=c,
    )
ax.axhline(0, color=navy, lw=0.6)
ax.set_xticks([0.02, 0.04, 0.08])
ax.set_xlabel("korak kvadrature")
ax.set_ylabel("JF2 − izravno")
ax.legend(frameon=False, fontsize=8)
finish(fig, "return")
