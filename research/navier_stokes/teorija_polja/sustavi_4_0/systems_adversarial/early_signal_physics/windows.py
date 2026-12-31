"""Descriptive comparisons on pairs of actual fields. No interpolation or prediction."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from compare import check, keys, load, peak
from fields import one
from histories import DATA, dump, events, quantities, read, rows, write


def scalar():
    out = []
    for s in rows("sources.csv"):
        a = read(s)
        t = a["t"]
        q = quantities(a, float(s["nu"]))
        for e in events(t, q["Lp"], "Lp"):
            if e["direction"] != "down":
                continue
            i, j = np.searchsorted(t, [e["lo"], e["hi"]])
            assert min(a["P"][i], a["P"][j]) > 0
            x = dict(run=s["run"], case=s["case"], lo=t[i], hi=t[j])
            for k, idx in [("left", i), ("right", j)]:
                x["Fp_over_F_" + k] = a["Pp"][idx] / a["P"][idx]
                x["Dp_over_D_" + k] = a["Dp"][idx] / a["D"][idx]
                x["ellp_" + k] = q["ellp"][idx]
                x["Y_" + k] = a["Y"][idx]
            out.append(x)
    write(DATA / "relative.csv", out)
    return dict(
        n=len(out),
        joint=int(
            sum(
                x["Fp_over_F_left"] > x["Fp_over_F_right"]
                and x["Dp_over_D_left"] < x["Dp_over_D_right"]
                and min(x["Y_left"], x["Y_right"]) > 0
                and max(x["ellp_left"], x["ellp_right"]) < 0
                for x in out
            )
        ),
    )


def sample_rows():
    f = load("fields.csv")
    g = load("geometry.csv")
    t = load("tangents.csv")
    s = f.merge(g, on=keys + ["t"], validate="one_to_one").merge(
        t, on=keys + ["t", "sha256"], suffixes=("", "_rot"), validate="one_to_one"
    )
    assert len(s) == 753
    s["orientation_NS"] = s.orientation - s.rot_cut
    s["orientation_K"] = s.orientation
    s = s.sort_values(keys).reset_index(drop=True)
    check(s.Yp, s.Yp_K)
    check(s.Lp, s.Lp_K)
    return s


def create_extra(folder, s, ids):
    # Reuse shifted/refined measurements where already available.
    done = pd.concat([load("quadrature.csv"), load("other_quadrature.csv")])
    have = set(map(tuple, done[keys + ["method"]].values))
    work = []
    for i in ids:
        a = s.loc[i]
        for mode in ("fine", "shift"):
            if (a.run, a["case"], a.j, mode) in have:
                continue
            work.append((folder / a.run / (a["case"] + ".bin"), a.run, a["case"], int(a.j), mode))
    found = []
    with ProcessPoolExecutor(max_workers=3) as pool:
        for (_, r, c, j, _), (_, mode, res, _, dig) in zip(work, pool.map(one, work)):
            found.append(dict(run=r, case=c, j=j, sha256=dig, method=mode, **res))
    write(DATA / "window_quadrature.csv", found)


def relation(folder=None):
    s = sample_rows()
    a = s.groupby(["run", "case"], sort=False)
    b = a.shift(-1)
    valid = b.t.notna()
    assert (b.t[valid] > s.t[valid]).all()
    pos = (s.Y > 1e-9) & (b.Y > 1e-9)
    l = (s.Lp > 1e-9) & (b.Lp < -1e-9)
    prev = (s.Lp > 1e-9) & (b.Lp > 1e-9) & (a.Lp.shift(-2) < -1e-9)
    assert l.sum() == prev.sum() == 21
    ids = sorted({i + d for i in s.index[l] for d in (-1, 0, 1)})
    if folder:
        create_extra(folder, s, ids)
    q = pd.concat(
        [load(k) for k in ("quadrature.csv", "other_quadrature.csv", "window_quadrature.csv")]
    )
    out = pd.DataFrame(
        dict(
            run=s.run,
            case=s["case"],
            j=s.j,
            lo=s.t,
            hi=b.t,
            Y_positive=pos,
            relative_turn=l,
            prior_interval=prev,
            Lp_left=s.Lp,
            Lp_right=b.Lp,
            Y_left=s.Y,
            Y_right=b.Y,
            full_Lp_left=s.Lp_NS,
            full_Lp_right=b.Lp_NS,
        )
    )
    for k in [
        "ell",
        "Srms",
        "Dp_strain",
        "Dp_transport",
        "K_H",
        "orientation_K",
        "orientation_NS",
        "Fp_pressure",
        "Tp_pressure",
    ]:
        out["change_" + k] = b[k] - s[k]
    flags = (
        (b.ell < s.ell)
        & (b.Srms > s.Srms)
        & (b.Dp_strain > s.Dp_strain)
        & (b.Dp_transport > s.Dp_transport)
        & (b.K_H < s.K_H)
        & (b.orientation_K < s.orientation_K)
    )
    out["same_changes"] = flags
    out[valid].to_csv(DATA / "all_intervals.csv", index=False, float_format="%.15g")

    def aggregate(sub):
        return dict(
            n=int(sub.sum()),
            same_changes=int((sub & flags).sum()),
            declining_orientation_NS=int((sub & (b.orientation_NS < s.orientation_NS)).sum()),
            falling_longitudinal=int((sub & (b.Fp_pressure < s.Fp_pressure)).sum()),
            falling_transverse=int((sub & (b.Tp_pressure < s.Tp_pressure)).sum()),
            positive_KH=int((sub & (s.K_H > 0)).sum()),
        )

    result = dict(
        scalar=scalar(),
        relative=aggregate(l),
        previous=aggregate(prev),
        other_positive=aggregate(pos & ~l),
        other_positive_except_prior=aggregate(pos & ~l & ~prev),
        same_Lp_NS=int((l & (s.Lp_NS > 0) & (b.Lp_NS < 0)).sum()),
        max_tangent_error=peak(s.error),
        negative_KH=int((s.K_H < 0).sum()),
    )
    for method in ("fine", "shift"):
        w = (
            s.loc[ids]
            .merge(
                q[q.method == method],
                on=keys + ["sha256"],
                validate="one_to_one",
                suffixes=("", "_q"),
            )
            .sort_values(keys)
        )
        assert len(w) == 63

        def drops(key):
            return np.diff(w[key].to_numpy().reshape(-1, 3), axis=1)

        result[method] = dict(
            frames=len(w),
            decrease_count=int((drops("orientation_q") < 0).sum()),
            largest_orientation_change=float(drops("orientation_q").max()),
            max_abs_err_orientation=peak(w.orientation - w.orientation_q),
            max_abs_err_pressure_turn=peak(w.Tp_pressure - w.Tp_pressure_q),
        )
    for k in ("Lp", "Yp", "Fp"):
        base = s[k + "_K"]
        full = s[k + "_NS"]
        desc = (base > 1e-9) & (b[k + "_K"] < -1e-9)
        same = (full > 1e-9) & (b[k + "_NS"] < -1e-9)
        result[k] = dict(
            down=int(desc.sum()),
            down_both=int((desc & same).sum()),
            opposite_sign_nodes=int(
                ((abs(base) > 1e-9) & (abs(full) > 1e-9) & (base * full < 0)).sum()
            ),
        )
    dump(DATA / "window_checks.json", result)
    print(result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--all", type=Path)
    relation(p.parse_args().all)
