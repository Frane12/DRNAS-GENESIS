"""One history, actual times, no restart. Prefixes use trapezoids unless stated."""

import gzip
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, simpson

HERE = Path(__file__).resolve().parent
NU = 0.004
N = 64


def read(path):
    return np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8").view(
        np.recarray
    )


def save(path, cols):
    names = list(cols)
    a = np.column_stack(list(cols.values()))
    assert np.isfinite(a).all()
    if path.suffix == ".gz":
        with gzip.GzipFile(filename=str(path), mode="wb", mtime=0) as f:
            np.savetxt(
                f, a, fmt="%.15g", delimiter=",", header=",".join(names), comments=""
            )
    else:
        np.savetxt(
            path, a, fmt="%.15g", delimiter=",", header=",".join(names), comments=""
        )


def integral(y, x):
    return cumulative_trapezoid(y, x=x, initial=0.0)


def zeros(y, t, steps=None):
    return [
        {
            "left": int(i if steps is None else steps[i]),
            "t": t[i] - y[i] * (t[i + 1] - t[i]) / (y[i + 1] - y[i]),
        }
        for i in np.flatnonzero(y[:-1] * y[1:] < 0)
    ]


def native(h, output):
    # In the mobile export E and enstrophy_mean are half norms.
    t = h.t
    Z = 2 * h.enstrophy_mean
    a = h.D / NU
    r = h.Ddot / (2 * NU)
    lo = (N * np.sin(np.pi / N) / np.pi) ** 2
    hi = 3 * (N / np.pi) ** 2
    den = (hi - a / Z) * (a - lo * Z)
    assert np.all(den > 0)
    bottom = h.Y**2 / Z + (r - h.Y * a / Z) ** 2 / den
    residual = h.Ydot - h.Pdot_mac + h.Ddot
    geom = (
        h.stretch2
        + h.pressure_signed
        + h.visc_omega
        + h.visc_strain
        + h.R_center
        + h.R_mac
    )
    assert np.max(abs(residual)) < 1e-10
    assert np.max(abs(geom - h.Pdot_mac)) < 1e-10
    cy = integral(h.Ydot, t)
    cz = integral(2 * h.Y, t)
    hiJ = h.Ydot - bottom
    columns = {
        "k": h.k,
        "t": t,
        "U": 2 * h.energy_mean,
        "Z": Z,
        "Y": h.Y,
        "Ydot": h.Ydot,
        "P": h.P_mac,
        "D": h.D,
        "Pdot": h.Pdot_mac,
        "Ddot": h.Ddot,
        "pressure": h.pressure_signed,
        "iso": h.pressure_iso,
        "aniso": h.pressure_aniso,
        "stretch": h.stretch2,
        "visc_omega": h.visc_omega,
        "visc_strain": h.visc_strain,
        "R_center": h.R_center,
        "R_mac": h.R_mac,
        "omega": h.omega_max,
        "flag": h.resolution_flag,
        "quality": h.quality_mask,
        "grad_v2_lower": bottom,
        "LuJ_upper": hiJ,
        "residual_Y": h.Y - h.Y[0] - cy,
        "residual_Z": Z - Z[0] - cz,
    }
    keys = [
        "k",
        "t",
        "U",
        "Z",
        "Y",
        "Ydot",
        "omega",
        "flag",
        "quality",
        "grad_v2_lower",
        "LuJ_upper",
    ]
    save(output / "history.csv.gz", {k: columns[k] for k in keys})
    save(
        output / "sources.csv.gz",
        {k: v for k, v in columns.items() if k not in keys or k in ("k", "t")},
    )
    groups = {}
    for i, j in [
        (0, 42),
        (42, 71),
        (71, 123),
        (123, 284),
        (284, 800),
        (800, 5579),
        (0, 5579),
    ]:

        def total(x, i=i, j=j):
            return np.trapezoid(x[i : j + 1], x=t[i : j + 1])

        groups[f"{i}-{j}"] = {
            "t0": t[i],
            "t1": t[j],
            "delta_Y": h.Y[j] - h.Y[i],
            "Pdot": total(h.Pdot_mac),
            "minus_Ddot": -total(h.Ddot),
            "stretch": total(h.stretch2),
            "pressure": total(h.pressure_signed),
            "visc": total(h.visc_omega + h.visc_strain),
            "defects": total(h.R_center + h.R_mac),
            "integrated_Ydot": total(h.Ydot),
            "error": h.Y[j] - h.Y[i] - total(h.Ydot),
        }
    return {
        "n": len(t),
        "Y_zeros": zeros(h.Y, t),
        "Ydot_zeros": zeros(h.Ydot, t),
        "Pdot_zeros": zeros(h.Pdot_mac, t),
        "Ddot_zeros": zeros(h.Ddot, t),
        "negative_pressure": int(sum(h.pressure_signed < 0)),
        "negative_jerk_bound": int(sum(hiJ < 0)),
        "bound_zeros": zeros(hiJ, t),
        "resolution_flags": np.bincount(h.resolution_flag.astype(int)).tolist(),
        "peak_Z_index": int(Z.argmax()),
        "X_max": max(Z) / Z[0],
        "peak_omega_index": int(h.omega_max.argmax()),
        "intervals": groups,
        "excess_peak": int(hiJ.argmin()),
        "min_bound": min(hiJ),
    }


def prefix(a, output, tag, stride=1):
    if stride > 1:
        take = np.unique(np.r_[np.arange(0, len(a), stride), len(a) - 1])
        a = a[take]
    t = a.t

    def it(x):
        return integral(x, t)

    w = 1 / (1 + np.log(a.X))
    W = it(w)
    wp = -w * w * a.ellp
    Q = a.Qr + a.Qa
    debit = -it(w * a.Fp * a.h)
    # JF1 for the cell-centred discrete convection.
    A_prime = -a.Aj - a.C2 + Q - a.M
    edge = W * a.A
    j = it(W * a.Aj)
    c = it(W * a.C2)
    shift = it(W * a.M)
    square = it(W * Q)
    P = edge + j + c + shift + debit
    jf2 = P - square
    direct = it(w * a.A) + debit
    store = w * a.E - a.E[0] - it(wp * a.E)
    ebar = w * a.Ebar - a.Ebar[0] - it(wp * a.Ebar)
    gap = w * (a.E - a.Ebar)
    # Endpoint difference minus initial difference. At t_1 the initial gap is not zero.
    bridge = ebar + gap - gap[0] - it(wp * (a.E - a.Ebar))
    np.testing.assert_allclose(store, bridge, atol=2e-14)
    # R5 with trapezoids in dF', automatically including the numerical jumps.
    ri = integral(W * a.h, a.Fp)
    r5 = W * (a.A - a.Fp * a.h) + j + c + ri - it(W * a.Qrel)
    # The unweighted enstrophy identity is a separate comparison.
    deltaY = a.Y - a.Y[0]
    L = it(a.LuJ)
    V = it(a.grad_v2)
    assert np.max(abs(a.LuJ + a.grad_v2 - a.Ydot)) < 5e-11
    np.testing.assert_allclose(it(a.Ydot), L + V, rtol=0, atol=1e-11)
    heat = it(a.vJ_visc)
    acc = it(a.vJ)
    rows = {
        "k": a.k,
        "t": t,
        "w": w,
        "W": W,
        "X": a.X,
        "Z": a.Z,
        "Y": a.Y,
        "Ydot": a.Ydot,
        "LuJ": a.LuJ,
        "grad_v2": a.grad_v2,
        "Jrms": np.sqrt(a.J2),
        "vJ": a.vJ,
        "delta_Y": deltaY,
        "int_LuJ": L,
        "int_grad_v2": V,
        "Y_budget_error": deltaY - L - V,
        "change_v2": (a.v2 - a.v2[0]) / 2,
        "int_vJ": acc,
        "int_visc": heat,
        "int_strain": acc - heat,
        "v_budget_error": (a.v2 - a.v2[0]) / 2 - acc,
        "F": a.F,
        "active": a.active,
        "edge": edge,
        "initial_edge": W * a.A[0],
        "int_Aj": j,
        "int_C2": c,
        "int_M": shift,
        "int_minus_v": debit,
        "P": P,
        "Q": square,
        "JF2": jf2,
        "direct": direct,
        "storage": store,
        "Ebar_change": ebar,
        "weighted_gap": gap,
        "initial_gap": np.full(len(gap), gap[0]),
        "R5": r5,
        "integral_dFp": ri,
        "JF2_error": jf2 - direct,
        "storage_error": store - direct,
        "JF1_error": a.A - a.A[0] - it(A_prime),
        "initial_form": W * a.A[0] + W * it(A_prime) - it(W * A_prime) + debit,
    }
    np.testing.assert_allclose(
        jf2 - rows["initial_form"], W * rows["JF1_error"], atol=1e-11
    )
    if stride == 1:
        save(output / (tag + "_prefixes.csv.gz"), rows)
    idx = [
        i
        for i in [
            1,
            15,
            21,
            34,
            42,
            68,
            71,
            72,
            80,
            87,
            93,
            123,
            126,
            160,
            222,
            260,
            284,
            288,
            320,
            400,
            452,
            456,
            500,
            800,
            1024,
            1600,
            3200,
            3840,
            3872,
            4800,
            5579,
        ]
        if i in a.k
    ]
    return rows, {
        "n": len(a),
        "last": {k: v[-1] for k, v in rows.items()},
        "signed_J_zeros": zeros(a.LuJ, t, a.k),
        "vJ_zeros": zeros(a.vJ, t, a.k),
        "max_negative_LuJ": int(a.k[a.LuJ.argmin()]),
        "peak_QZ": int(a.k[a.grad_v2.argmax()]),
        "peak_Jrms": int(a.k[a.J2.argmax()]),
        "max_abs_edge": int(a.k[abs(edge).argmax()]),
        "max_gap": int(a.k[gap.argmax()]),
        "last_active": int(a.k[a.active > 0][-1]),
        "peak_JF2_error": int(a.k[abs(jf2 - direct).argmax()]),
        "max_abs_JF2_error": max(abs(jf2 - direct)),
        "peak_JF1_error": max(abs(rows["JF1_error"])),
        "continuity_error": max(abs(a.jet_resid)),
        "samples": idx,
    }


def heat(d, a, tag):
    b = read(d / (tag + ".heat.csv"))
    a = a[:71]
    t = a.t
    assert np.array_equal(a.k, 1 + np.arange(71)) and a.X.argmax() == 70
    # Match each inner integral to one receiver. The record measure is integrated
    # directly in log X; the crossing panel is approximated by a trapezoid.
    result = {}
    for method in (np.trapezoid, simpson):
        lines = []
        for i in range(len(t)):
            col = b[b.kt == i + 1]
            assert np.array_equal(col.ks, np.arange(i + 1) + 1)
            r = t[i] - t[: i + 1]

            def integrate(y, i=i, method=method):
                return method(y, x=t[: i + 1]) if i else 0.0

            rho = NU**4 / a.Z[i] ** 3
            row = {
                "direct": col.A2[-1] - col.Ain[-1],
                "fresh": col.fresh[-1],
                "cross": col.cross[-1],
                "via_Q": 2 * integrate(col.Q),
                "start": 2 * r[0] * col.Q[0],
                "gram": 2 * integrate(r * col.B2),
                "feedback": 2 * integrate(r * col.CY),
                "old_feedback": 2 * integrate(r * col.CY0),
            }
            row["JF4"] = row["start"] + row["gram"] + row["feedback"]
            np.testing.assert_allclose(
                row["direct"], row["fresh"] + row["cross"], rtol=1e-10, atol=1e-9
            )
            lines.append({k: rho * v for k, v in row.items()})
        e = np.log(a.X)
        work = {k: np.trapezoid([line[k] for line in lines], x=e) for k in row}
        work.update(
            error=work["JF4"] - work["direct"],
            centered_feedback=work["feedback"] - work["old_feedback"],
        )
        result[method.__name__] = work
        if method == np.trapezoid:
            vals = {k: integral([line[k] for line in lines], e) for k in row}
            save(d / (tag + "_heat.csv"), dict(k=a.k, t=t, **vals))
    return result


def compare(h, r, a):
    ix = r.k.astype(int)
    iy = a.k.astype(int)
    out = {}
    for name, x, y in [
        ("U", r.U, 2 * h.energy_mean[ix]),
        ("Z", r.Z, 2 * h.enstrophy_mean[ix]),
        ("D", NU * r.A2, h.D[ix]),
        ("Y", a.Y, h.Y[iy]),
        ("Ydot", a.Ydot, h.Ydot[iy]),
    ]:
        out[name] = {
            "max_abs": max(abs(x - y)),
            "last_abs": x[-1] - y[-1],
            "relative_to_peak": max(abs(x - y)) / max(abs(y)),
        }
        if name in ["U", "Z", "D"]:
            out[name].update(
                max_relative=max(abs(x / y - 1)), last_relative=x[-1] / y[-1] - 1
            )
    return out


if __name__ == "__main__":
    d = Path(sys.argv[1])
    h = read(d / "native.csv")
    report = {"archive": native(h, d)}
    for tag in ("main", "half"):
        a = read(d / (tag + ".csv.jet"))
        r = read(d / tag / "replay.csv")
        assert len(a) == int(r.saved.sum()) and np.array_equal(a.k, r.k[r.saved == 1])
        rows, full = prefix(a, d, tag)
        report[tag] = {
            "full": full,
            "decimated": prefix(a, d, tag, 2)[1],
            "heat": heat(d, a, tag),
            "replay": compare(h, r, a),
        }
        if tag == "main":
            keep = np.isin(a.k, full["samples"])
            save(d / "cuts.csv", {k: y[keep] for k, y in rows.items()})
    half = read(d / "half.csv.jet")
    full = read(d / "main.csv.jet")[: len(half)]
    ar = read(d / "native.csv.jet")
    assert np.array_equal(full.k, half.k)
    ri = ar.k.astype(int)
    report["raw5"] = {
        k: max(abs(x - y))
        for k, x, y in [
            ("U", ar.U, 2 * h.energy_mean[ri]),
            ("Z", ar.Z, 2 * h.enstrophy_mean[ri]),
            ("Y", ar.Y, h.Y[ri]),
            ("Ydot", ar.Ydot, h.Ydot[ri]),
        ]
    }
    r = read(d / "main" / "replay.csv")
    ix = r.k.astype(int)
    assert np.array_equal(ix, np.arange(1, 5580))
    assert np.max(abs(r.t - h.t[ix])) < 1e-10
    save(
        d / "errors.csv.gz",
        {
            "k": ix,
            "t": r.t,
            "U_relative": r.U / (2 * h.energy_mean[ix]) - 1,
            "Z_relative": r.Z / (2 * h.enstrophy_mean[ix]) - 1,
            "D_relative": NU * r.A2 / h.D[ix] - 1,
        },
    )
    report["endpoints"] = [
        {"k": int(q.k), "relative_L2": q.rel_L2, "relative_H2": q.rel_H2}
        for q in r
        if np.isfinite(q.rel_L2)
    ]
    for sub in (1, 2):
        f = read(d / f"focus{sub}.csv")
        report[f"focus{sub}"] = zeros(f.LuJ, f.t, f.k)
    assert len(report["focus1"]) == len(report["focus2"]) == 1
    report["step_max"] = {
        key: max(abs(full[key] - half[key]))
        for key in ["Y", "Ydot", "Z", "J2", "LuJ", "grad_v2", "A", "Qr", "Qa", "M"]
    }
    (d / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
