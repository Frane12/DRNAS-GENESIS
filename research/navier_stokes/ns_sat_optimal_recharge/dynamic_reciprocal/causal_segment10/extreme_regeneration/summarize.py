"""Recompute the signed totals and check every stored gate and prefix."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from periodic import FACTORS, metrics

maxerr = 0.0


def summarize(rows):
    global maxerr
    t = np.array([r["t"] for r in rows])
    assert len(t) > 1 and t[0] == 0 and np.all(np.diff(t) > 0)
    out = {}
    for m in map(str, FACTORS):
        a = [r["split"][m] for r in rows]
        y = np.array([r["rate"] for r in a])
        signed = np.array([r["signed_cost"] for r in a])
        price = np.array(
            [v["price"] if "price" in v else v["young"] + v["abs_mid"] for v in a]
        )
        assert (signed <= price + 1.0e-12).all()
        if "Jrate" in rows[0]:
            total = np.array([r["Jrate"] - 0.25 * r["rad"] for r in rows])
            err = max(
                abs(y + signed - total).max(), max(abs(v["split_error"]) for v in a)
            )
            maxerr = max(maxerr, err)
            assert err < 2e-10
        out[m] = dict(
            **metrics(t, y),
            signed=np.trapezoid(signed, t),
            price=np.trapezoid(price, t),
            simpson=simpson(y, x=t),
            total=np.trapezoid(y + signed, t),
        )
    assert np.ptp([r["total"] for r in out.values()]) < 1e-10
    return {"end": t[-1], "samples": len(t), "split": out}


def ensemble(path, horizon):
    with open(path) as f:
        data = list(csv.DictReader(f))
    assert len(data) == 5000 and len({(r["seed"], r["factor"]) for r in data}) == 5000
    assert all(
        abs(float(r["end"]) - horizon) < 1e-12
        if r["rejected"] == "False"
        else float(r["end"]) < horizon
        for r in data
    )
    if "error" in data[0]:
        assert max(float(r["error"]) for r in data) < 1.0e-12
    a = np.array(
        [[float(r[k]) for k in ("R", "signed", "price")] for r in data]
    ).reshape(1000, 5, 3)
    assert np.ptp(a[:, :, 0] + a[:, :, 1], axis=1).max() < 1.0e-12
    assert (a[:, :, 1] <= a[:, :, 2] + 1.0e-12).all()
    out = {}
    for m in map(str, FACTORS):
        v = [r for r in data if r["factor"] == m]
        assert [int(r["seed"]) for r in v] == list(range(1000))
        v = [r for r in v if r["rejected"] == "False"]
        best = {}
        for k in ["R", "longest", "regenerated", "rise"]:
            win = max(v, key=lambda r: float(r[k]))
            best[k] = [float(win[k]), int(win["seed"])]
        out[m] = {
            "completed": len(v),
            "positive": sum(float(r["R"]) > 0 for r in v),
            "repeated": sum(int(r["episodes"]) >= 2 for r in v),
            "best": best,
        }
    return out


if __name__ == "__main__":
    out = {
        "ensemble": ensemble("ensemble.csv", 0.02),
        "renewal": ensemble("renewal.csv", 0.30),
    }
    for path in sorted(Path().glob("*.json")):
        if path.name in {
            "summary.json",
            "interband_heat_tail_numeric_readback.json",
            "combined_threshold_fall_rise_readback.json",
        } or path.name.startswith("independent_main_audit_"):
            continue
        if path.name.startswith("padded_"):
            for r in json.loads(path.read_text()):
                x = r["split"]["1.0"]
                assert (
                    abs(x["rate"] + x["signed_cost"] - r["Jrate"] + r["rad"] / 4)
                    < 1.0e-11
                )
            continue
        data = json.loads(path.read_text())
        if path.name.startswith("N"):
            assert len(data) == 15
            res = summarize(data)
            res["J_error"] = max(abs(r["J_error"]) for r in data)
            res["trap_entropy_error"] = (
                np.trapezoid(
                    [r["Jrate"] - r["rad"] for r in data], [r["t"] for r in data]
                )
                - data[-1]["Phi"]
                + data[0]["Phi"]
            )
        elif path.name.startswith("compare_"):
            res = {k: summarize(v) for k, v in data.items()}
        else:
            rows = data["rows"]
            res = summarize(rows)
            if "stop" in data:
                assert max(r["tail"] for r in rows) < 1e-4
                if data["stop"]:
                    assert (
                        data["stop"]["tail"] > 1e-4
                        and data["stop"]["rejected_t"] > rows[-1]["t"]
                    )
                res["stop"] = data["stop"]
                res["prefix"] = {
                    str(t): summarize([r for r in rows if r["t"] <= t + 1e-12])
                    for t in (0.02, 0.1, 0.3, 0.5, 1.0, 2.0, 5.0)
                    if any(abs(r["t"] - t) < 1e-12 for r in rows)
                }
        out[path.stem] = res
    out["max_split_error"] = maxerr
    Path("summary.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(out["ensemble"])
    for k, v in out.items():
        if isinstance(v, dict) and "split" in v:
            print(k, v["end"], v["split"]["1.0"]["R"], v["split"]["1.0"]["simpson"])
    print("max split error", maxerr)
