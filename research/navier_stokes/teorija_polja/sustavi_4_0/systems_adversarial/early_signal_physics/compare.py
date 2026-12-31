"""Cross-check each recipient, preserve sign changes and both endpoints of each interval."""

import numpy as np
import pandas as pd

from histories import DATA, dump, events, read, rows, write


def load(name):
    return pd.read_csv(DATA / name, float_precision="round_trip")


def peak(a):
    return float(np.max(np.abs(np.asarray(a))))


def check(a, b, tol=3e-10):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


keys = ["run", "case", "j"]


def close_bands(f):
    o = load("ordered.csv.gz")
    assert not o.duplicated(keys + ["r", "p", "q"]).any() and len(o) == len(f) * 125
    o["Fp"] = o.Fp_r + o.Fp_p + o.Fp_q
    s = load("moments.csv")
    b = s.merge(
        o.groupby(keys + ["r"], as_index=False)[["Etransfer", "F", "Fp", "Dp_nonlinear"]].sum(),
        on=keys + ["r"],
        how="left",
        validate="one_to_one",
    ).fillna(0.0)
    assert (b.loc[b.r >= 5, ["E", "Z", "D", "F", "Fp"]] == 0).all().all()
    b["Y"] = b.F - b.D
    b["Dp"] = b.Dp_nonlinear + b.Dp_diffusion
    b["Yp"] = b.Fp - b.Dp
    b["Et"] = b.Etransfer - 2 * b.Z * b.case.map(dict(zip(f.case, f.nu)))
    discrepancy = {}
    for s in rows("sources.csv"):
        if s["geometry"] != "True":
            continue
        a = read(s)
        z = b[(b["run"] == s["run"]) & (b["case"] == s["case"])]
        for idx, u in z.groupby("r"):
            step = (len(a) - 1) // (len(u) - 1)
            h = a[::step]
            assert len(h) == len(u)
            check(u.t, h["t"])
            for k, raw in [
                ("E", "E"),
                ("Z", "Z"),
                ("D", "D"),
                ("Etransfer", "F"),
                ("F", "P"),
                ("Y", "Y"),
                ("Yp", "Yp"),
            ]:
                err = peak(u[k].to_numpy() - h[raw + str(idx)])
                assert err < 1e-10, (s, k, idx, err)
                discrepancy[k] = max(discrepancy.get(k, 0.0), err)
    out = (
        b.groupby(keys, as_index=False)
        .sum(numeric_only=True)
        .merge(f, on=keys, suffixes=("_bands", ""))
    )
    for k in ("E", "Z", "F", "D", "Y", "Fp", "Dp", "Yp"):
        check(out[k], out[k + "_bands"])
    check(out.Etransfer, 0.0)
    check(out.Et, -2 * out.nu * out.Z)
    b.to_csv(DATA / "recipients.csv", index=False, float_format="%.15g")
    return discrepancy


def responses(f):
    all_events = []
    differences = []
    starts = []
    for (run, c), a in f.groupby(["run", "case"]):
        s = a.sort_values("t").reset_index(drop=True)
        t = s.t.to_numpy()
        obs = [
            "Lp",
            "Yp",
            "Y",
            "Fp",
            "Dp",
            "ellp",
            "Fp_pressure",
            "Tp_pressure",
            "orientation",
            "Tp",
            "K_H",
            "K_J",
            "K_rotation",
            "Gp_K",
            "G",
            "Dp_strain",
            "Dp_transport",
            "Dpp",
            "Fp_cut",
            "Tp_direct",
        ]
        for k in obs:
            for e in events(t, s[k].to_numpy(), k):
                all_events.append(dict(run=run, case=c, **e))
                if k not in ("Lp", "Yp", "Y", "Fp"):
                    continue
                l, r = s.iloc[np.searchsorted(t, e["lo"])], s.iloc[np.searchsorted(t, e["hi"])]
                d = {
                    key: r[key] - l[key]
                    for key in [
                        "F",
                        "D",
                        "Fp",
                        "Dp",
                        "Y",
                        "Yp",
                        "A",
                        "Fp_pressure",
                        "Fp_cut",
                        "Dp_strain",
                        "Dp_transport",
                        "Dp_diffusion",
                        "orientation",
                        "K_H",
                        "Tp_pressure",
                        "Tp",
                        "G",
                        "ell",
                        "Srms",
                    ]
                }
                check(d["Y"], d["F"] - d["D"])
                check(
                    d["Yp"],
                    d["A"]
                    + d["Fp_pressure"]
                    + d["Fp_cut"]
                    - 2 * d["Dp_strain"]
                    - d["Dp_transport"]
                    - d["Dp_diffusion"],
                )
                rr = {}
                for target, den in [("Fp", "F"), ("Dp", "D")]:
                    rr[target + "_relative"] = (
                        (r[target] / r[den] - l[target] / l[den])
                        if min(l[den], r[den]) > 1.0e-10
                        else None
                    )
                differences.append(
                    dict(run=run, case=c, **e, **{"delta_" + k: v for k, v in {**d, **rr}.items()})
                )
        for _, v in s.iterrows():
            starts.append(
                dict(
                    run=run,
                    case=c,
                    t=v.t,
                    F=v.F,
                    D=v.D,
                    Y=v.Y,
                    L=v.F / v.D,
                    Fp=v.Fp,
                    Dp=v.Dp,
                    Lp=v.Lp,
                    Yp=v.Yp,
                    F_relative=v.Fp / v.F if v.F > 1.0e-10 else None,
                    D_relative=v.Dp / v.D,
                    ell=v.ell,
                    ellp=v.ellp,
                    Srms=v.Srms,
                    squared_stretch=v.A,
                    longitudinal_pressure=v.Fp_pressure,
                    orientation_part=v.orientation,
                    for_Fp_cut=v.Fp_cut,
                    V=v.Dp_strain,
                    B=v.Dp_transport,
                    diffusion=v.Dp_diffusion,
                    transverse_pressure=v.Tp_pressure,
                    Tp=v.Tp,
                    Tp_direct=v.Tp_direct,
                    KH=v.K_H,
                    KJ=v.K_J,
                    G=v.G,
                    Gp_K=v.Gp_K,
                    Dpp=v.Dpp,
                )
            )
    write(DATA / "timeline.csv", starts)
    write(DATA / "field_events.csv", all_events)
    write(DATA / "field_changes.csv", differences)


def run():
    f = load("fields.csv")
    g = load("geometry.csv")
    assert len(f) == len(g) == 753
    tests = {
        "snapshot_rows": len(f),
        "scalar_rows": int(sum(int(x["steps"]) + 1 for x in rows("sources.csv"))),
        "matrix_rows": len(f) * 125,
        "recipient_max_abs_error": close_bands(f),
    }
    f = f.merge(g, on=keys + ["t"], validate="one_to_one")
    assert len(f) == 753
    f["A"] = f.Fp_parallel + f.Fp_turn
    f["Fp_cut"] = f.Fp_cut_omega + f.Fp_cut_strain
    f["ellp"] = 0.5 * f.ell * (f.Y / f.Z - f.Dp / f.D)
    check(f.G, (f.Dp_strain + f.Dp_transport) / (2 * f.nu))
    check(f.Yp, f.A + f.Fp_pressure + f.Fp_cut - 2 * f.Dp_strain - f.Dp_transport - f.Dp_diffusion)
    check(f.Fp, f.A + f.Fp_pressure + f.Fp_cut - f.Dp_strain)
    check(f.Dp, f.Dp_strain + f.Dp_transport + f.Dp_diffusion)
    check(f.Dpp, 2 * f.nu * (f.Gp_K - f.nu * f.Mp))
    responses(f)
    cols = [k for k in f if k.startswith("err")] + [
        "poisson_rms",
        "pressure_work",
        "div_rms",
        "trace_rms",
        "T1",
        "Dp_gradS",
        "Fp_nu_strain",
    ]
    tests["max_abs"] = {k: peak(f[k]) for k in cols}
    assert max(v for k, v in tests["max_abs"].items() if k != "err_Tp_quad") < 1e-8
    q = load("quadrature.csv").merge(
        f, on=keys + ["t", "sha256"], suffixes=("_test", ""), validate="many_to_one"
    )
    assert len(q) == 50
    for method, s in q.groupby("method"):
        tests[method] = {
            k: peak(s[k] - s[k + "_test"])
            for k in ("Fp", "Dp", "Y", "Fp_pressure", "orientation", "Tp_pressure", "Tp")
        }
    tests["cases"] = {}
    for (run, c), a in f.groupby(["run", "case"]):
        tests["cases"][run + "_" + c] = {
            "residual_peak": peak(a.residual_rms),
            "Tp_quadrature_discrepancy": peak(a.err_Tp_quad),
            "KH_min": min(a.K_H),
            "KH_max": max(a.K_H),
            "Dpp_error": peak(a.error_Dpp),
        }
    dump(DATA / "checks.json", tests)
    print(
        tests["snapshot_rows"],
        "fields,",
        tests["matrix_rows"],
        "ordered triples. Max recipient errors",
        tests["recipient_max_abs_error"],
    )


if __name__ == "__main__":
    run()
