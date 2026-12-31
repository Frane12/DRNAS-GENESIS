"""Recontract only stored MAC histories of the same two transported labels."""

import json

import numpy as np
from scipy.integrate import simpson

from histories import DATA, ROOT, events, sha, write

RAW = ROOT.parent / "spatial_zone_replay"


def get(name):
    return json.loads((RAW / name).read_bytes())


def check(a, b, tol=3e-13):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def tensor(n):
    manifest = get("multilevel_summary.json")["sha256"]
    if n == 128:
        parts = [get("multilevel_128_dense_part_%d.json" % i) for i in range(1, 6)]
        a = dict(parts[0], rows=[])
        for q in parts:
            assert dict(q, rows=[]) == dict(a, rows=[])
            a["rows"].extend(q["rows"])
        assert (
            sha((json.dumps(a, separators=(",", ":")) + "\n").encode())
            == manifest["multilevel_128_minmod_8.json"]
        )
    else:
        f = f"multilevel_{n}_minmod.json"
        assert sha((RAW / f).read_bytes()) == manifest[f]
        a = get(f)
    assert a["band_edges"] == [0, 4, 16, "infinity"] and a["label_mass_error"] < 1e-12
    return a


def local(r, n, channel):
    # C already contains pressure. CP is the embedded projected part, not extra work.
    z, e, p, pe, s, h, v, w, m, me = [
        np.array(r[k]) for k in ("CZ", "CE", "CPZ", "CPE", "SZ", "SE", "VZ", "VE", "MZ", "ME")
    ]
    assert all(vv.shape == (2, 2, 3, 3, 3, 3) for vv in (z, e, p, pe))
    nd = ~np.eye(3, dtype=bool)
    for t in (p, pe):
        check(t.sum((0, 1)), 0.0)
    for t in (z, e):
        check(t.sum((0, 1))[nd], 0.0)
    for t in (s, h, v, w):
        check(t.sum(0)[nd], 0.0)
    for t in (m, me):
        check(t.sum(0), 0.0)
    check(w.sum(0), -2 * 0.002 * s.sum(0))
    check(e.sum(), 0.0)
    eg = e.sum((0, 1, 3))
    check(eg + eg.transpose(2, 1, 0), 0.0)
    check(z[:, :, 2, 2].sum((2, 3)), channel["channel"])
    check(p[:, :, 2, 2].sum((2, 3)), channel["pressure_channel"])
    check(r["t"], channel["t"])
    y = z.sum((1, 4, 5)) + v + m
    rate = e.sum((1, 4, 5)) + w + me
    check(y[:, 2, 2], channel["material_rate"])
    check(s[:, 2, 2], channel["Z_zone"])
    check(y.sum(), z.sum() + v.sum())
    check(rate.sum(), w.sum())
    assert r["checks"]["projected_force_rel"] < 5e-11
    for i, name in enumerate(("A", "B")):
        yield dict(
            grid=n,
            k=r["k"],
            t=r["t"],
            zone=name,
            Z=s[i].sum(),
            E=h[i].sum(),
            Y=y[i].sum(),
            Et=rate[i].sum(),
            flow_E=channel["kinetic_pressure"][i],
            full_projected_Z=z[i].sum(),
            visc_Z=v[i].sum(),
            motion_Z=m[i].sum(),
            full_projected_E=e[i].sum(),
            visc_E=w[i].sum(),
            motion_E=me[i].sum(),
            ZL=s[i, 0, 0],
            ZM=s[i, 1, 1],
            ZH=s[i, 2, 2],
            Zcross=s[i][nd].sum(),
            YL=y[i, 0, 0],
            YM=y[i, 1, 1],
            YH=y[i, 2, 2],
            Ycross=y[i][nd].sum(),
            EH=h[i, 2, 2],
            EHt=rate[i, 2, 2],
            Yglobal=y.sum(),
            YHglobal=y[:, 2, 2].sum(),
            fromA=z[i, 0, 2, 2].sum(),
            fromB=z[i, 1, 2, 2].sum(),
            fromA_MM=z[i, 0, 2, 2, 1, 1],
            fromB_MM=z[i, 1, 2, 2, 1, 1],
            pressure_A_MM=p[i, 0, 2, 2, 1, 1],
            pressure_B_MM=p[i, 1, 2, 2, 1, 1],
            VH=v[i, 2, 2],
            MH=m[i, 2, 2],
            force_error=r["checks"]["projected_force_rel"],
        )


def run():
    full, zone, ev, attr, integ = [], [], [], [], []
    for label in ("128_minmod_2", "128_upwind_1", "160_minmod_2", "96_minmod_2"):
        name = RAW / ("channels_" + label + ".json")
        assert sha(name.read_bytes()) == get("channels_summary.json")["sha256"][name.name]
        h = get(name.name)
        assert h["label_mass_error"] < 1e-12 and max(h["checks"].values()) < 1.0e-12
        run = name.stem[9:]
        n = h["N"]
        series = []
        for pt in h["rows"]:
            t = pt["t"]
            C, P, V = np.array(pt["channel"]), np.array(pt["pressure_channel"]), pt["visc_zone"]
            M = np.array([pt["label_flux"], -pt["label_flux"]])
            Y = np.sum(C, axis=1) + V + M
            check(Y, pt["material_rate"])
            check(Y.sum(), pt["Y_H"])
            check(P.sum(1), 0)
            check(pt["inward_flux"], pt["outward_flux"])
            check(
                pt["pressure_flux"],
                pt["p_in"] * pt["inward_flux"] - pt["p_out"] * pt["outward_flux"],
            )
            check(pt["pressure_flux"], pt["kinetic_pressure"][0])
            rec = dict(
                run=run,
                k=pt["k"],
                t=t,
                YH=pt["Y_H"],
                flux_in=pt["inward_flux"],
                flux_out=pt["outward_flux"],
                p_in=pt["p_in"],
                p_out=pt["p_out"],
                work_A=pt["kinetic_pressure"][0],
                work_B=pt["kinetic_pressure"][1],
            )
            for i, reg in enumerate("AB"):
                for j, src in enumerate("AB"):
                    rec["C_" + src + reg] = C[i, j]
                    rec["P_" + src + reg] = P[i, j]
                rec["V_" + reg], rec["M_" + reg] = V[i], M[i]
                rec["YH_" + reg], rec["ZH_" + reg] = Y[i], pt["Z_zone"][i]
                rec["fixed_rate_" + reg] = Y[i] - M[i]
            series.append(rec)
        zone.extend(series)

        def arr(key):
            return np.array([s[key] for s in series])

        times = arr("t")
        for tag in series[0]:
            if tag in ("run", "k", "t", "flux_in", "flux_out", "p_in", "p_out", "ZH_A", "ZH_B"):
                continue
            for event in events(times, arr(tag), tag):
                ev.append(dict(run=run, **event))
                if tag in ("YH_A", "YH_B", "YH"):
                    i, j = np.searchsorted(times, [event["lo"], event["hi"]])

                    def delta(k):
                        return sum(
                            series[j][k + reg] - series[i][k + reg]
                            for reg in ("AB" if tag == "YH" else tag[-1])
                        )

                    check(
                        sum(delta(k) for k in ("C_A", "C_B", "V_", "M_")),
                        event["right"] - event["left"],
                    )
                    attr.append(
                        dict(
                            run=run,
                            **event,
                            delta=event["right"] - event["left"],
                            delta_source_A=delta("C_A"),
                            delta_source_B=delta("C_B"),
                            delta_V=delta("V_"),
                            delta_M=delta("M_"),
                            embedded_delta_PA=delta("P_A"),
                            embedded_delta_PB=delta("P_B"),
                        )
                    )
        for reg in "AB":
            for stride in (1, 2):
                for rule, fun in [("trapezoid", np.trapezoid), ("simpson", simpson)]:

                    def integrate(k):
                        return fun(arr(k + reg)[::stride], x=times[::stride])

                    delta = arr("ZH_" + reg)[-1] - arr("ZH_" + reg)[0]
                    all_rate = integrate("YH_")
                    integ.append(
                        dict(
                            run=run,
                            zone=reg,
                            every=stride,
                            method=rule,
                            delta=delta,
                            int_rate=all_rate,
                            error=all_rate - delta,
                            fromA=integrate("C_A"),
                            fromB=integrate("C_B"),
                            V=integrate("V_"),
                            M=integrate("M_"),
                            pressure_work=integrate("work_"),
                        )
                    )
        if h["method"] == "minmod":
            a = tensor(n)
            check(a["label_initial_Z_share"], h["label_initial_Z_share"])
            tab = {s["k"]: s for s in h["rows"]}
            for r in a["rows"]:
                check(r["label_mass"], h["label_mass"])
                full.extend(local(r, n, tab[r["k"]]))
    assert len(full) == 46 and len(zone) == 65 * 3 + 129
    for f, records in [
        ("channels", zone),
        ("zone_events", ev),
        ("zone_changes", attr),
        ("zone_integrals", integ),
        ("tensor_totals", full),
    ]:
        write(DATA / (f + ".csv"), records)
    print(
        "Checked",
        len(zone),
        "material rows and",
        len(full) // 2,
        "complete pairs of 324-term budgets.",
    )


if __name__ == "__main__":
    run()
