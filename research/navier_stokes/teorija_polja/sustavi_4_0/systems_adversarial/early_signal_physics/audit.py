"""Regression checks for the reported controls, missing cases and measured sign failures."""

import json

import numpy as np

from compare import check, keys, load
from fields import DATA


def run():
    report = json.loads((DATA / "window_checks.json").read_text())
    assert report["scalar"] == dict(n=34, joint=34)
    for k in ("relative", "previous"):
        assert (
            report[k]["n"]
            == report[k]["same_changes"]
            == report[k]["declining_orientation_NS"]
            == 21
        )
    for k, num in [("Lp", (21, 21)), ("Yp", (15, 7)), ("Fp", (5, 0))]:
        assert (report[k]["down"], report[k]["down_both"]) == num
    for k in ("shift", "fine"):
        assert report[k]["decrease_count"] == 42
    w = load("all_intervals.csv")
    cases = w.groupby(["run", "case"])
    assert len(w) == 732 and len(cases) == 21
    assert (cases[["relative_turn", "prior_interval"]].sum() == 1).all().all()
    other = w.loc[w.Y_positive & ~w.relative_turn]
    assert (len(other), other.same_changes.sum()) == (642, 339)
    s = load("fields.csv")
    assert len(s) == 753 and len(load("other_fields.csv")) == 63
    before = w[w.relative_turn | w.prior_interval]
    assert before.Y_positive.all()
    for delta in (0, 1):
        m = before[keys].copy()
        m["j"] += delta
        a = m.merge(s, on=keys, validate="one_to_one")
        assert len(a) == 42 and (a[["Dp_strain", "Dp_transport", "orientation"]] > 0).all().all()
    t = load("tangents.csv")
    x = t.query("run=='n48d1' and case=='tg' and j==47").iloc[0]
    assert x.Yp_K < 0 < x.Yp_NS
    check(x.Yp_NS - x.Yp_K, x.tail_receiver + x.tail_velocity + x.tail_vorticity)
    p = load("tensor_totals.csv")
    assert (p.Y < 0).all() and (p[p.zone == "B"].flow_E < 0).all()
    check(p.Y, p.YL + p.YM + p.YH + p.Ycross)
    middle = p[(np.abs(p.t - 37.015386) < 1e-5) & (p.zone == "B")]
    assert len(middle) == 3 and (middle.YH > 0).all()
    z = load("zone_changes.csv")
    b = z[z.signal == "YH_B"]
    assert set(b.run) == {"128_minmod_2", "128_upwind_1"} and len(b) == 4
    m = b[b.run == "128_minmod_2"].set_index("direction")
    assert (m.delta_M < 0).all() and 0 > m.loc["down", "delta"] > m.loc["down", "delta_M"]
    assert m.loc["up", "delta_source_A"] > m.loc["up", "delta"] > 0
    q = load("stress.csv")
    assert len(q) == 8 and q.n.sum() == 1775 and (q.sample_minima == 1).all()
    check(q.dFp - q.dDp, q.dYp)
    assert (q.L_pre_warning < q.L_min_row).all()
    print("Event, pressure, direction, zone, censoring and truncation checks passed.")


if __name__ == "__main__":
    run()
