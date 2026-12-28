"""Read-only checks on every split and numerical lane, plus original archived fields."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from experiment import FACTORS, NU, ROOT, totals


def read(name):
    return json.loads(Path(name).read_text())


def series(rows, nu=NU, physical=False):
    # Align Simpson panels at .02 and .10 in the continuation. The additional
    # .05 point is retained in the raw files for the nested time checks.
    panels = [r for r in rows if not physical or r["t"] != 0.05]
    t = np.array([r["t"] for r in panels])
    assert len(t) >= 3 and t[0] == 0 and np.all(np.diff(t) > 0)
    z = [r["Z"] for r in panels]
    u = [r["U"] for r in panels]
    err = max(abs(v["split_error"]) for r in rows for v in r["split"].values())
    assert err < 1e-10
    scores = {str(c): totals(panels, c) for c in FACTORS}
    check = np.ptp([r["R"] + r["signed_cost"] for r in scores.values()])
    assert check < 1.0e-10
    for v in scores.values():
        assert abs(v["R"] - v["joint"] - v["mid"]) < 1.0e-10
        assert abs(v["R"] + v["signed_cost"] - v["total"]) < 1.0e-10
        assert v["gap_min"] >= -1.0e-12
        v["margin"] = v["bound"] - 0.75 * v["J"]
        assert v["margin"] >= -1.0e-10
    return {
        "end": t[-1],
        "panels": len(t) - 1,
        "X": max(z) / z[0],
        "energy_defect": u[-1] - u[0] + 2 * nu * simpson(z, x=t),
        "max_split_error": err,
        "cost_invariance_error": check,
        "thresholds": scores,
    }


def ensemble(name):
    with open(name) as f:
        data = list(csv.DictReader(f))
    assert len(data) == 5000
    values = np.array(
        [
            [
                float(r[k])
                for k in (
                    "R",
                    "signed_cost",
                    "total",
                    "mid",
                    "joint",
                    "cost",
                    "gap_min",
                )
            ]
            for r in data
        ]
    )
    assert np.isfinite(values).all()
    rem, signed, total, mid, joint, price, gap = values.T
    assert np.max(abs(rem - joint - mid)) < 1e-12
    assert np.max(abs(total - rem - signed)) < 1e-12
    assert np.ptp(total.reshape(1000, 5), axis=1).max() < 1.0e-12
    assert np.min(price - signed) > 0 and np.min(gap) > 0
    report = {}
    for c in FACTORS:
        x = [r for r in data if float(r["c"]) == c]
        assert [int(r["seed"]) for r in x] == list(range(1, 1001))
        best = {}
        for key in ("first", "R", "longest", "rise", "regenerated"):
            w = max(x, key=lambda r: float(r[key]))
            best[key] = {
                "seed": int(w["seed"]),
                "value": float(w[key]),
                "ties": sum(r[key] == w[key] for r in x),
            }
        report[str(c)] = {
            "best": best,
            "positive": sum(float(r["R"]) > 0 for r in x),
            "repeats": sum(int(r["episodes"]) >= 2 for r in x),
            "max_tail": max(float(r["tail"]) for r in x),
            "high_tail": sum(float(r["tail"]) > 1e-4 for r in x),
        }
    return report


def history(n, m, h):
    tag = f"n{n}_h{h}"
    hist = read(tag + "_history.json")
    rows = read(tag + f"_m{m}.json")
    assert all(r["tail"] <= 1.0e-4 for r in hist[:-1]) and hist[-1]["tail"] > 1.0e-4
    for rec, v in zip([r for r in hist if r["save"]], rows, strict=True):
        assert (
            rec["t"] == v["t"]
            and abs(rec["Z"] - v["Z"]) < 1e-9
            and abs(rec["U"] - v["U"]) < 1e-9
        )
    prefixes = {}
    for t in (0.02, 0.1, 0.5, 1.0, 2.0, 5.0, rows[-1]["t"]):
        if t <= rows[-1]["t"]:
            a = [r for r in rows if r["t"] <= t]
            assert a[-1]["t"] == t
            prefixes[str(t)] = series(a, physical=True)
            prefixes[str(t)]["native_X"] = (
                max(q["Z"] for q in hist if q["t"] <= t) / hist[0]["Z"]
            )
    return {"prefixes": prefixes, "M": m, "stop": hist[-1], "last_saved": rows[-1]["t"]}


if __name__ == "__main__":
    out = {}
    for lane in ["N320-primary", "N320-half", "N352-spatial"]:
        rows = read(ROOT.parent / (lane + ".json"))
        assert len(rows) == 15
        out[lane] = series(rows, 1.0e-8)
    for n, m in [(48, 64), (64, 90), (96, 128), (128, 180)]:
        for h in (0, 1):
            out[f"n{n}_h{h}"] = history(n, m, h)
    out["shifted"] = series(read("shifted.json"))
    out["conservative"] = series(read("conservative.json")["rows"])
    out["coarse"] = ensemble("screen.csv")
    out["refined"] = ensemble("refined.csv")
    for p in sorted(Path().glob("winner_*.json")):
        d = read(p)
        assert d["tail"] <= 1.0e-4
        out[p.stem] = series(d["rows"])
    Path("report.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print("All checks passed")
