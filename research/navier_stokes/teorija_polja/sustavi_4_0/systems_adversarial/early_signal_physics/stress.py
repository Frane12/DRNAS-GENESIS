"""Re-read only the eight pre-existing native series and their published tensor rows."""

import json

import numpy as np

from fields import DATA, ROOT, sha, write
from histories import events

src = ROOT.parent / "physics_singular_stress"


def run():
    out, changes, geo = [], [], []
    tab = {}
    for lane in ("n48", "n48half", "n64", "n80", "n80half", "n96", "n112", "n128"):
        path = src / lane / "history.csv"
        run = path.parent.name
        a = np.genfromtxt(path, names=True, delimiter=",")
        tab[run] = a
        t, Z, F, D, Y, Fp, Dp, Yp, Dpp, k2 = [
            a[k] for k in ("t", "Z", "P", "D", "Y", "Pdot", "Ddot", "Ydot", "Dddot", "k2")
        ]
        L = F / D
        f, d = Fp / F, Dp / D
        lp = L * (f - d)
        ell = 1 / np.sqrt(k2)
        for actual, ref in [
            (Y, F - D),
            (Yp, Fp - Dp),
            (k2, D / (0.02 * Z)),
            (Yp, D * lp + Dp * (L - 1)),
        ]:
            np.testing.assert_allclose(actual, ref, rtol=2e-13)
        for k, x in [
            ("Lp", lp),
            ("Yp", Yp),
            ("Y", Y),
            ("Fp", Fp),
            ("Dp", Dp),
            ("Dpp", Dpp),
            ("prms_p", a["prms_dot"]),
        ]:
            for e in events(t, x, k):
                changes.append(dict(run=run, **e))
        br = events(t, lp, "Lp")
        assert len(br) == 1 and br[0]["direction"] == "down"
        i, j = np.searchsorted(t, [br[0]["lo"], br[0]["hi"]])
        assert f[i] > f[j] and d[i] < d[j] and min(Y) > 0 and min(Yp) > 0
        assert np.all(np.diff(ell) < 0) and np.all(Dpp > 0)
        q = np.argmin(Yp)
        safe = np.flatnonzero(a["tail"] <= 0.005)[
            -1
        ]  # last native row before original tail warning
        assert j < q < safe and Fp[safe] > Fp[q] and Dp[safe] > Dp[q] and Yp[safe] > Yp[q]
        # All local minima of sampled Yp. A lower or higher derivative is not a sign crossing.
        minima = np.flatnonzero((Yp[1:-1] < Yp[:-2]) & (Yp[1:-1] < Yp[2:])) + 1
        out.append(
            dict(
                run=run,
                sha256=sha(path.read_bytes()),
                n=len(a),
                Lp_lo=t[i],
                Lp_hi=t[j],
                Fp_over_F_lo=f[i],
                Fp_over_F_hi=f[j],
                Dp_over_D_lo=d[i],
                Dp_over_D_hi=d[j],
                time_min_Yp=t[q],
                sample_minima=len(minima),
                Yp_min=Yp[q],
                Fp_at_min=Fp[q],
                Dp_at_min=Dp[q],
                t_pre_warning=t[safe],
                Yp_pre_warning=Yp[safe],
                dFp=Fp[safe] - Fp[q],
                dDp=Dp[safe] - Dp[q],
                dYp=Yp[safe] - Yp[q],
                L_min_row=L[q],
                L_pre_warning=L[safe],
                ell_min_row=ell[q],
                ell_pre_warning=ell[safe],
                Z_pre_warning=Z[safe],
                last_t=t[-1],
                last_tail=a["tail"][-1],
            )
        )
    for name in ("geometry", "geometry_high"):
        for r in json.loads((src / (name + ".json")).read_text()):
            a = tab[r["path"]]
            ii = np.flatnonzero(a["t"] == r["t"])
            assert len(ii) == 1
            x = a[ii.item()]
            gp = sum(
                r[k] for k in ("stretch", "rotation", "pressure", "heterogeneity", "viscosity")
            )
            assert r["pressure"] < 0 and r["pressure_vortex_production"] < 0 and gp > 0
            np.testing.assert_allclose(
                [gp, gp + r["galerkin_difference"]],
                [r["direct_full"], r["direct_galerkin"]],
                rtol=1.0e-13,
            )
            geo.append(
                dict(
                    run=r["path"],
                    file=r["file"],
                    t=x["t"],
                    Z=x["Z"],
                    Y=x["Y"],
                    L=x["P"] / x["D"],
                    Fp=x["Pdot"],
                    Dp=x["Ddot"],
                    Yp=x["Ydot"],
                    P_long=r["pressure_vortex_production"],
                    KH=r["pressure"],
                    Gp_full=gp,
                    Gp_K=r["direct_galerkin"],
                    tail=x["tail"],
                )
            )
    assert len(out) == 8 and len(geo) == 17
    for name, rows in [("stress", out), ("stress_events", changes), ("stress_geometry", geo)]:
        write(DATA / (name + ".csv"), rows)
    print("Extra histories and tensor rows checked", sum(q["n"] for q in out), len(geo))


if __name__ == "__main__":
    run()
