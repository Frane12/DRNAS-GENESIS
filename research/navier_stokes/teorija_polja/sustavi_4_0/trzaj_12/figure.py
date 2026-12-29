"""Croatian overview from the saved numerical tables, no solver required."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

from ledger import read

d = Path(__file__).resolve().parent / "data"
src = read(d / "history.csv.gz")
r = read(d / "main_prefixes.csv.gz")
dense = read(d / "focus1.csv")
raw = read(d / "native_jet.csv")
t = r.t
blue = "#1d5299"
green = "#007664"
red = "#b53622"
grey = "#485c71"
ink = "#132c44"

mpl.rcParams.update(
    {
        "font.size": 11,
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "axes.labelcolor": grey,
        "xtick.color": grey,
        "ytick.color": grey,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.top": False,
        "axes.spines.bottom": False,
        "axes.titleweight": "bold",
        "axes.titlecolor": ink,
        "axes.titlesize": 13,
        "axes.titlepad": 37,
    }
)
fig, axs = plt.subplots(2, 2, figsize=(13.5, 8.5))
fig.subplots_adjust(
    top=0.776, bottom=0.124, left=0.076, right=0.975, hspace=0.61, wspace=0.206
)
fig.text(
    0.076,
    0.933,
    "12 vrtloga  /  Trzaj od rasta do dugog opadanja",
    size=21,
    weight="bold",
)
fig.text(
    0.076,
    0.886,
    "Izvorni MAC zapis i neovisno ponavljanje  •  64³  •  ν = 0,004  •  bez vanjske sile  •  vrijeme T do 315,25",
    size=12,
    color=grey,
)


def style(ax, title, xlim, xticks):
    ax.set_title(title, loc="left")
    ax.grid(axis="y", color="#dce6ee", lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.xaxis.set_major_formatter(
        FuncFormatter(lambda x, pos: f"{x:g}".replace(".", ","))
    )
    ax.yaxis.set_major_formatter(
        FuncFormatter(lambda x, pos: f"{x:g}".replace(".", ","))
    )


def legend(ax, ncol=2):
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(-0.01, 1.012),
        ncol=ncol,
        frameon=False,
        fontsize=10,
        borderaxespad=0,
        handlelength=1.8,
        columnspacing=1.2,
        handletextpad=0.5,
    )


a, b, c, e = axs.flat
style(a, "A   Vrhovi u izvornom zapisu", (0, 3.8), np.arange(0, 4, 0.5))
for y, color, label in [
    (src.Z, blue, r"$Z/Z_0$"),
    (src.omega, green, r"$|\omega|_{\max}/|\omega_0|_{\max}$"),
]:
    p = np.argmax(y)
    a.plot(src.t, y / y[0], color=color, lw=2.3, label=label)
    a.plot(src.t[p], y[p] / y[0], "o", color=color, ms=6)
    a.annotate(
        f"T = {src.t[p]:.3f}".replace(".", ","),
        (src.t[p], y[p] / y[0]),
        xytext=(7, 8),
        textcoords="offset points",
        color=color,
        size=10,
    )
a.set_ylim(0.6, 1.83)
legend(a)
style(b, "B   Doprinosi zakrivljenosti enstrofije", (0, 6), np.arange(7))
b.axhline(0, color=grey, lw=0.7)
b.plot(t, r.grad_v2, lw=2.1, c=green, label=r"$\|\nabla_h v\|^2$")
b.plot(t, r.LuJ, lw=2.1, c=red, label=r"$\langle L_h u,J\rangle$")
b.plot(t, r.Ydot, lw=1.9, c=ink, label=r"$\dot Y$  (zbroj)")
b.plot(t[np.argmin(r.LuJ)], min(r.LuJ), "o", c=red)
b.plot(t[np.argmax(r.grad_v2)], max(r.grad_v2), "o", c=green)
b.set_ylim(-26, 26)
legend(b, 3)
style(
    c,
    "C   Veličina trzaja kroz cijelu putanju",
    (-1, 320),
    [0, 50, 100, 150, 200, 250, 300],
)
c.set_yscale("log")
c.plot(t, r.Jrms, c=blue, lw=2.3, label=r"$\|J\|_2$ u ponavljanju")
c.plot(
    raw.t,
    np.sqrt(raw.J2),
    "o",
    ms=6,
    mfc="white",
    mec=red,
    mew=1.5,
    label="iz spremljenih polja",
)
c.set_yticks(10.0 ** np.arange(-6, 1, 2))
c.set_ylim(2e-7, 5)
legend(c)
style(e, "D   Promjena predznaka u repu", (30, 320), [50, 100, 150, 200, 250, 300])
e.axhline(0, color=grey, lw=0.9)
e.plot(
    t,
    r.LuJ / r.grad_v2,
    c=red,
    lw=2.2,
    label=r"$\langle L_h u,J\rangle /\|\nabla_h v\|^2$",
)
e.plot(
    raw.t[-1],
    raw.LuJ[-1] / raw.grad_v2[-1],
    "o",
    mec=red,
    mew=1.5,
    mfc="white",
    label="završno polje",
)
i = np.flatnonzero(dense.LuJ > 0)[0]
sw = np.interp(0, dense.LuJ[i - 1 : i + 1], dense.t[i - 1 : i + 1])
e.plot(sw, 0, "o", c=ink, ms=6)
e.annotate(
    f"T ≈ {sw:.2f}".replace(".", ","),
    (sw, 0),
    xytext=(-65, 18),
    textcoords="offset points",
    color=ink,
    weight="bold",
    size=10,
)
e.set_ylim(-1, 0.8)
legend(e)
fig.text(
    0.076,
    0.047,
    "Vodoravne osi prikazuju vrijeme T. U panelima B–D korištena je poludiskretna jednadžba. Linije povezuju uzorke.",
    color=grey,
    size=10.4,
)
fig.savefig(d / "trzaj.png", dpi=150)

# Distinguish the sign of the individual jerk term from the full material test.
g = read(d / "main_residual.csv.gz")
fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5.5))
fig.subplots_adjust(top=0.695, bottom=0.197, left=0.076, right=0.978, wspace=0.216)
fig.text(0.076, 0.91, "12 vrtloga  /  Kada se vraća ostatak?", size=21, weight="bold")
fig.text(
    0.076,
    0.85,
    "Svi integrali počinju u prvom dostupnom polju. Sjenčanje označuje najveći uzorkovani porast iz prethodnog minimuma.",
    size=11.4,
    color=grey,
)
style(a, "A   Što ostaje nakon vremenskog kvadrata", (0, 10), range(0, 11, 2))
style(b, "B   Oporavak unutar pada enstrofije", (1, 7), range(1, 8))
i = int(np.argmax(g.Gamma - np.minimum.accumulate(g.Gamma)))
j = int(np.argmin(g.Gamma[: i + 1]))
for ax in [a, b]:
    ax.axvspan(t[j], t[i], color="#e6f4f3", zorder=-2)
for y, clr, lab in [
    (g.int_J_minus_Q, red, r"$\int W A_j - \mathcal{Q}$"),
    (g.JF2, blue, r"$\mathcal{P}-\mathcal{Q}$"),
    (g.Gamma, green, r"$\Gamma_h$ s rubovima"),
]:
    a.plot(t, 1000 * y, color=clr, lw=2.3, label=lab)
a.axhline(0, color=grey, lw=0.9)
a.set_ylim(-68, 32)
a.set_yticks([-60, -40, -20, 0, 20])
a.scatter(
    t[np.argmax(g.int_J_minus_Q)], 1000 * np.max(g.int_J_minus_Q), s=28, c=red, zorder=3
)
legend(a, 3)
for y, clr, lab in [
    (g.I_R, blue, r"$I_{R,h}$"),
    (g.Gamma, green, r"$\Gamma_h$"),
    (g.via_JF2, ink, "preko JF2"),
]:
    b.plot(
        t,
        1000 * y,
        color=clr,
        lw=1.2 if clr == ink else 2.4,
        ls=(0, (3, 4)) if clr == ink else "-",
        label=lab,
    )
b.set_ylim(-37.3, -31.85)
b.scatter(t[[j, i]], 1000 * g.Gamma[[j, i]], s=33, color=green, zorder=4)
for idx, dx, dy in [(j, -26, -26), (i, -24, 11)]:
    b.annotate(
        "T = " + f"{t[idx]:.3f}".replace(".", ","),
        (t[idx], 1000 * g.Gamma[idx]),
        xytext=(dx, dy),
        textcoords="offset points",
        size=10,
        weight="bold",
        color=green,
    )
legend(b, 3)
fig.text(
    0.076,
    0.063,
    "Vodoravno je vrijeme T, okomito vrijednost u tisućinkama. Od T = 9,896 do 315,25 na pregledanim rezovima nema novog doprinosa.",
    color=grey,
    size=10.4,
)
fig.savefig(d / "povrat.png", dpi=150)
