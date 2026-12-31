"""Audit preserved scalar histories. No solver calls, no synthesized rows."""

import argparse
import csv
import gzip
import json
from fractions import Fraction as R
from pathlib import Path

import numpy as np

from fields import CASES, DATA, FOLDERS, ROOT, nu, sha, write

ADJ = ROOT.parent.parent
SCALAR = ROOT / "series"
EPS = 1e-9


def visc(c):
    return 35 / 5631 if c in ("nemM", "nemP") else nu(c)


def dump(path, d):
    path.write_text(json.dumps(d, indent=2, allow_nan=False, ensure_ascii=False) + "\n")


def collect(folder, reference):
    """Preserve the accepted CSVs bit for bit. Check against previously published roundings."""
    SCALAR.mkdir(exist_ok=True)
    records = []
    for src in sorted(list(folder.glob("n*d*/*.csv")) + list(folder.glob("*_dt01.csv"))):
        if ".pad." in src.name or ".pressure." in src.name:
            continue
        if src.parent == folder:
            case = src.stem.split("_")[0][:-2]
            run = "n" + src.stem.split("_")[0][-2:] + "dt01"
            ref = reference / (src.stem + ".csv.gz")
        else:
            case = src.stem
            run = src.parent.name
            ref = reference / run / (case + "_series.csv.gz")
        a = np.genfromtxt(src, names=True, delimiter=",")
        b = np.genfromtxt(ref, names=True, delimiter=",")
        assert len(a) == len(b)
        for k in a.dtype.names:
            np.testing.assert_allclose(
                a[k], b[k], rtol=6e-14, atol=2e-15, err_msg=str(src) + " " + k
            )
        field = src.with_suffix(".bin")
        target = SCALAR / (run + "_" + case + ".csv.gz")
        target.write_bytes(gzip.compress(src.read_bytes(), compresslevel=6, mtime=0))
        records.append(
            dict(
                run=run,
                case=case,
                nu=visc(case),
                steps=len(a) - 1,
                dt=a["t"][1],
                end=a["t"][-1],
                raw_csv_sha256=sha(src.read_bytes()),
                archived_gz_sha256=sha(ref.read_bytes()),
                bin_sha256=sha(field.read_bytes()),
                bytes=field.stat().st_size,
                geometry=(case in CASES and run in FOLDERS),
            )
        )
    assert len(records) == 46
    write(DATA / "sources.csv", records)


def rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def events(t, x, tag, eps=EPS):
    """All brackets between resolved samples. Intervening zeros retained in source and count."""
    assert (np.diff(t) > 0).all() and np.isfinite(x).all()
    ids = np.flatnonzero(abs(x) > eps)
    return [
        dict(
            signal=tag,
            direction="up" if x[r] > 0 else "down",
            lo=t[l],
            hi=t[r],
            left=x[l],
            right=x[r],
            unresolved=r - l - 1,
        )
        for l, r in zip(ids, ids[1:])
        if x[l] * x[r] < 0
    ]


def read(row):
    path = SCALAR / (row["run"] + "_" + row["case"] + ".csv.gz")
    assert sha(gzip.decompress(path.read_bytes())) == row["raw_csv_sha256"]
    return np.genfromtxt(path, names=True, delimiter=",")


def quantities(a, vis):
    F, D, Fp, Dp, z, y = [a[k] for k in ("P", "D", "Pp", "Dp", "Z", "Y")]
    vals = dict(
        Lp=(Fp - (F / D) * Dp) / D,
        Yp=a["Yp"],
        Y=y,
        Fp=Fp,
        Dp=Dp,
        ellp=0.5 * np.sqrt(2 * vis * z / D) * (y / z - Dp / D),
        F=F,
    )
    for i in range(7):
        for tag, k in [
            ("transfer", "F"),
            ("production", "P"),
            ("net", "Y"),
            ("netp", "Yp"),
            ("transferp", "Fp"),
        ]:
            vals[tag + str(i)] = a[k + str(i)]
    return vals


def summary():
    ev, controls, windows = [], [], []
    for s in rows("sources.csv"):
        r, c = s["run"], s["case"]
        a = read(s)
        t = a["t"]
        assert len(a) == int(s["steps"]) + 1
        vis = float(s["nu"])
        F, D, Fp, Dp, z, y = [a[k] for k in ("P", "D", "Pp", "Dp", "Z", "Y")]
        err = max(
            [abs(y - F + D).max(), abs(a["Yp"] - Fp + Dp).max()]
            + [
                abs(sum(a[k + str(i)] for i in range(7)) - a[k]).max()
                for k in ["E", "Z", "P", "D", "Y", "Yp"]
            ]
            + [abs(sum(a[k + str(i)] for i in range(7))).max() for k in ["F", "Fp"]]
        )
        assert err < 2e-10, (r, c, err)
        tags = quantities(a, vis)
        curves = {k: events(t, x, k) for k, x in tags.items()}
        for name, brackets in curves.items():
            for e in brackets:
                idx = np.searchsorted(t, e["lo"])
                ev.append(
                    dict(
                        run=r,
                        case=c,
                        **e,
                        Y=y[idx],
                        F=F[idx],
                        D=D[idx],
                        L=F[idx] / D[idx],
                        Fp=Fp[idx],
                        Dp=Dp[idx],
                        eta_tail=a["tail"][idx],
                    )
                )
        for marker in ("Lp", "Yp", "Fp"):
            for e in curves[marker]:
                if e["direction"] != "down":
                    continue
                idx = np.searchsorted(t, e["hi"])
                if not (y[idx] > EPS and y[np.searchsorted(t, e["lo"])] > EPS):
                    continue
                after = [b for b in curves["Y"] if b["direction"] == "down" and b["lo"] >= t[idx]]
                end = np.searchsorted(t, after[0]["lo"]) if after else len(t) - 1
                windows.append(
                    dict(
                        run=r,
                        case=c,
                        signal=marker,
                        lo=e["lo"],
                        hi=e["hi"],
                        Yhi=y[idx],
                        Yend=y[-1],
                        last_sample=t[-1],
                        first_peak_lo=after[0]["lo"] if after else "",
                        first_peak_hi=after[0]["hi"] if after else "",
                        no_peak_through=t[end],
                        min_Y_to_left_or_end=min(y[idx : end + 1]),
                        change_F=F[end] - F[idx],
                        change_D=D[end] - D[idx],
                        change_Y=y[end] - y[idx],
                        response="sampled" if after else "right_censored",
                    )
                )
        ctr = dict(
            run=r,
            case=c,
            end=t[-1],
            nu=vis,
            dt=t[1],
            Yend=y[-1],
            Fend=F[-1],
            Dend=D[-1],
            Ypend=a["Yp"][-1],
            max_tail=max(a["tail"]),
            max_dt_fraction=max(a["dt_fraction"]),
            max_div=max(abs(a["div"])),
            max_balance_error=err,
        )
        for k in ("Lp", "Yp", "Y", "Fp", "Dp", "ellp", "transfer1", "net1"):
            ctr[k + "_sign_changes"] = " ".join(
                f"{e['direction']}[{e['lo']:.9g},{e['hi']:.9g}]" for e in curves[k]
            )
        controls.append(ctr)
    write(DATA / "events.csv", ev)
    write(DATA / "controls.csv", controls)
    write(DATA / "signals.csv", windows)


def taylor():
    prior = ADJ / "shift_feedback"
    turns = json.loads((prior / "turns/results.json").read_text())
    shift = json.loads((prior / "results.json").read_text())
    vals = json.loads((ADJ / "global_exchange/results_public.json").read_text())
    table = []
    checks = {}
    for run, v in turns.items():
        for r in v["events"]:
            j = r["id"]
            a = r["before"]
            F, D, Y = a["F"], a["D"], a["Y"]
            Fp, Dp = a["Ft_direct"] + a["Ft_feedback"], -a["minus_Dt"]
            assert abs(Y - F + D) < 1e-12 and abs(a["Yt"] - Fp + Dp) < 1e-12
            tag = str(32 >> (j // 4)) + ":" + str(j % 4)
            table.append(
                dict(
                    run=run,
                    id=j,
                    component="Z" if j == 16 else "xyzd"[j % 4],
                    length="" if j == 16 else np.sqrt(shift[run]["shifts"][tag]["r2"]),
                    direction=r["sign"],
                    lo=r["left_t"],
                    hi=r["right_t"],
                    F=F,
                    D=D,
                    L=F / D,
                    Y=Y,
                    direct=a["Ft_direct"],
                    feedback=a["Ft_feedback"],
                    Fp=Fp,
                    Dp=Dp,
                    Yp=a["Yt"],
                    F_relative=Fp / F if F > 1e-12 else "",
                    D_relative=Dp / D,
                    Lp=(Fp - F / D * Dp) / D,
                )
            )
        if not run.startswith("tg"):
            continue
        d = shift[run]
        start, peak = [r for r in table if r["run"] == run and r["id"] == 16]
        assert (
            peak["lo"] == d["Z_peak_t"]
            and start["direction"] == "up"
            and peak["direction"] == "down"
        )
        z = d["Zmax"] / 2
        scale = peak["Dp"] - peak["D"] * peak["Y"] / z
        checks[run] = dict(
            z_sample_peak=z,
            young_ell_upper=np.sqrt(0.04 * z / start["D"]),
            initial_ell=1 / np.sqrt(3),
            peak_left_ell=np.sqrt(0.04 * z / peak["D"]),
            S_rms=np.sqrt(z),
            S_rms_rate=peak["Y"] / (2 * np.sqrt(z)),
            Dp_Z=peak["D"] * peak["Y"] / z,
            Dp_scale=scale,
            frac_scale=scale / peak["Dp"],
            ellp_over_ell=-0.5 * scale / peak["D"],
            delta_Fp=peak["Fp"] - start["Fp"],
            delta_direct=peak["direct"] - start["direct"],
            delta_feedback=peak["feedback"] - start["feedback"],
            delta_Dp=peak["Dp"] - start["Dp"],
            delta_Yp=peak["Yp"] - start["Yp"],
        )
        assert (
            start["Y"] < 0 and start["Dp"] > 0 and checks[run]["young_ell_upper"] < 1 / np.sqrt(3)
        )
    write(DATA / "original_turns.csv", table)
    assert len(table) == 54
    # Values from the published six-decimal text. No reconstruction of missing derivatives.
    early = []
    for t, L, Y in ((1.44, 1.323768, 0.022368), (1.665, 1.304474, 0.023900)):
        D = Y / (L - 1)
        early.append(
            dict(
                t=t,
                L=L,
                Y=Y,
                D_approx=D,
                F_approx=D + Y,
                ell_upper_approx=np.sqrt(0.04 * checks["tg48"]["z_sample_peak"] / D),
            )
        )
    # Two published rates on the same row, taken from the scale follow-up.
    m = early[1]
    m.update(
        relative_F=0.44324,
        relative_D=0.56928,
        Fp_approx=0.44324 * m["F_approx"],
        Dp_approx=0.56928 * m["D_approx"],
    )
    m["Yp_approx"] = m["Fp_approx"] - m["Dp_approx"]
    later = next(
        r for r in table if r["run"] == "tg48" and r["id"] == 16 and r["direction"] == "down"
    )
    checks["change_from_1_665_to_2_7225_approx"] = {
        k: later[k] - m[k + "_approx"] for k in ("F", "D", "Fp", "Dp", "Yp")
    }
    checks["rounded_text_only"] = early
    checks["tg48_integrated_energy_transfers"] = [
        p - m for p, m in zip(vals["tg48"]["positive"], vals["tg48"]["negative"])
    ]
    assert abs(sum(checks["tg48_integrated_energy_transfers"])) < 1e-14
    dump(DATA / "original.json", checks)


def taylor_initial_exact():
    """Compute initial Taylor-Green moments by rational integration of trigonometric polynomials."""
    from math import factorial as fac

    import sympy as sp

    x, y, z = sp.symbols("x y z")
    coords = (x, y, z)
    co, si = sp.cos, sp.sin
    u = sp.Matrix([si(x) * co(y) * co(z), -co(x) * si(y) * co(z), 0])
    p = (co(2 * x) + co(2 * y)) * (2 + co(2 * z)) / 16
    A = u.jacobian(coords)
    H = sp.hessian(p, coords)
    N = -(A * u + sp.Matrix([sp.diff(p, a) for a in coords]))
    lap = lambda f: sum(sp.diff(f, a, 2) for a in coords)
    assert sp.trigsimp(lap(p) + (A * A).trace()) == 0
    assert all(sp.trigsimp(lap(n) + 8 * n) == 0 for n in N)
    assert all(sp.trigsimp(lap(v) + 3 * v) == 0 for v in u)
    S = (A + A.T) / 2
    w = sp.Matrix([A[2, 1] - A[1, 2], A[0, 2] - A[2, 0], A[1, 0] - A[0, 1]])

    def mean(expr):
        poly = sp.Poly(sp.expand_trig(expr), *[f(a) for a in coords for f in (si, co)])
        val = 0
        for powers, c in poly.terms():
            if any(k % 2 for k in powers):
                continue
            for i in range(0, 6, 2):
                m, n = powers[i : i + 2]
                c *= sp.Rational(
                    fac(m) * fac(n),
                    4 ** ((m + n) // 2) * fac(m // 2) * fac(n // 2) * fac((m + n) // 2),
                )
            val += c
        return val

    a = dict(
        Z=mean(w.dot(w)) / 2,
        F=mean(w.dot(S * w)),
        N2=mean(N.dot(N)),
        G=mean((S * w).dot(S * w)),
        Hp=mean(-w.dot(H * w)),
    )
    assert a["F"] == 0 and (a["Z"], a["N2"], a["G"], a["Hp"]) == (
        R(3, 8),
        R(1, 64),
        R(1, 32),
        R(3, 64),
    )
    assert a["G"] + a["Hp"] == 5 * a["N2"]
    a["k2_second_coefficient"] = 8 * 5 * a["N2"] / (2 * a["Z"])
    dump(DATA / "initial.json", {k: str(v) for k, v in a.items()})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--collect",
        nargs=2,
        type=Path,
        help="original CSV/bin directory and published returns/data",
    )
    a = p.parse_args()
    if a.collect:
        collect(*a.collect)
    taylor()
    taylor_initial_exact()
    summary()
    print("Checked 54 original transitions, initial TG moments and 46 stored time series.")
