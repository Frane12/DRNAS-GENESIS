"""Plot only the observations named in the manuscript."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
import json

root = Path(__file__).resolve().parent


def read(name):
    return json.loads((root / "results" / (name + ".json")).read_text())


ink = "#15344A"
sea = "#00766E"
rust = "#B9441E"
plt.rcParams.update(
    {
        "font.size": 10.2,
        "axes.labelcolor": ink,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.edgecolor": "#aac0c7",
        "pdf.fonttype": 42,
    }
)


def start(h=2.2):
    fig, ax = plt.subplots(figsize=(6.3, h))
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dfebef", lw=0.8)
    ax.set_axisbelow(True)
    return fig, ax


def save(fig, key):
    fig.tight_layout(pad=0.4)
    fig.savefig(root / (key + ".pdf"), bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


fig, ax = start(2.42)
t = np.linspace(-np.pi, np.pi, 401)
c = 4425750980653 / 754654231800
ax.axhline(0, color=ink, lw=0.8)
ax.fill_between(
    t, 0, c + 9 * np.cos(t), where=c + 9 * np.cos(t) < 0, color=rust, alpha=0.16
)
ax.plot(t, c + 9 * np.cos(t), lw=2.5, color=sea)
ax.scatter(
    [-np.pi, 0, np.pi], [c - 9, c + 9, c - 9], s=42, zorder=3, color=[rust, sea, rust]
)
ax.set_xticks(np.arange(-2, 3) * np.pi / 2, ["−π", "−π/2", "0", "π/2", "π"])
ax.set_xlim(-3.28, 3.28)
ax.set_ylim(-4, 16)
ax.set_ylabel("Početni Z″")
ax.text(-3.05, 10, "Z″ = 5,864608 + 9 cos θ", fontweight="bold")
ax.text(2.23, 1.3, "pad Z", color=rust)
ax.set_xlabel("Kut preostale faze θ")
save(fig, "faza")
fig, ax = start(2.35)
r = read("doubling")["N320-primary"]
x = np.arange(5)
ax.axhline(r["simpson"], color=ink, ls="--", lw=1.3)
ax.plot(
    x,
    [p["action"] for p in r["nested"].values()],
    color=rust,
    marker="s",
    label="Samo rubovi u laboratoriju",
)
ax.plot(
    x,
    [p["irreducible_lower"] for p in r["nested"].values()],
    color=sea,
    marker="o",
    label="Ograda neovisna o translaciji",
)
ax.text(0.02, 1831, "Simpson   1819,68", fontsize=9)
ax.set_xticks(x, list(r["nested"]))
ax.set_ylim(1380, 1880)
ax.set_ylabel("Kvadrat nelinearnog člana\nintegriran po vremenu")
ax.set_xlabel("Broj dijelova iste etape")
ax.legend(loc="lower right", frameon=False, fontsize=9)
save(fig, "prijelaz")
fig, ax = start(1.95)
m = read("mac")["mapped"]["terms"]
x = np.array(list(m.values())) * 1000
ax.barh(range(4), x, color=[sea if v > 0 else rust for v in x], height=0.62)
ax.axvline(0, color=ink, lw=0.8)
for i, v in enumerate(x):
    ax.text(
        v + (0.09 if v > 0 else -0.09),
        i,
        f"{v:+.3f}".replace(".", ","),
        ha="left" if v > 0 else "right",
        va="center",
        fontsize=9,
    )
ax.set_xlim(-1.85, 5.75)
ax.set_yticks(
    range(4),
    ["Izostavljeni modovi", "MAC unutar reza", "Konačan korak", "Nelinearnost izlaza"],
)
ax.invert_yaxis()
ax.set_xlabel("Doprinos razlici u Z′  (× 10⁻³)")
ax.grid(False)
save(fig, "bilanca")

fig, ax = start(2.38)
d = read("donors")["N320-primary"]["samples"]
ax.axhline(0, color=ink, lw=0.8)
for m, col, style in [("(3, 0, 0)", sea, "o-"), ("(3, 4, 0)", rust, "s-")]:
    ax.plot(
        [1000 * x["t"] for x in d],
        [x["modes"][m]["transfer"] for x in d],
        style,
        color=col,
        label=m,
        markersize=3.5,
    )
ax.axvspan(55, 60, color=ink, alpha=0.065)
ax.set_xlabel("Vrijeme  (× 10⁻³)")
ax.set_ylabel("Neto prijenos energije")
ax.set_xticks(np.arange(0, 61, 10))
ax.legend(
    loc="upper center", bbox_to_anchor=(0.5, 1.24), ncol=2, frameon=False, fontsize=9
)
save(fig, "donori")
