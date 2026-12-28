"""Regression and cross-implementation checks on all shipped evidence."""

import sys
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from evolve import Engine
from experiment import FACTORS, NU, ROOT, Cube, Mesh
from fast import evaluate, native
from measure import expand
from reduce235 import read


def native_check(base):
    n = 24
    g = Engine(n, base / "sample.so")
    native(g, 32)
    cube = Cube(n)
    mesh = Mesh((32,) * 3)
    worst = 0.0
    for seed in [35, 248, 490, 914]:
        a = cube.initial(seed)
        v = g.extract(a)
        refs = np.zeros(3)
        pyrefs = None
        for i in range(9):
            if i:
                a = cube.step(a, 0.0025)
                g.step(v, 0.0025)
            assert np.max(abs(v - g.extract(a))) < 1.0e-13
            if i in (0, 4, 8):
                pyrefs, x, s = mesh.evaluate(expand(v, 32), NU, pyrefs)
                y = evaluate(g, v, i * 0.0025, refs)
                for k in x:
                    worst = max(worst, abs(x[k] - y[k]))
                for m, part in s.items():
                    for k in part:
                        worst = max(
                            worst,
                            abs(y["split"][m][k] - part[k]) / max(1.0, abs(part[k])),
                        )
    assert worst < 1.0e-10
    print("max normalized cross-implementation discrepancy", worst)
    g.lib.release_sampler(g.sampler)
    g.close()


def evidence():
    data = read("report.json")
    replay = read("replay.json")
    assert all(v["identical"] for v in replay["runs"].values())
    independent = read("conservative.json")
    assert independent["field_relative"] < 1.0e-12
    assert (
        independent["scalar_abs"] < 1.0e-10 and independent["price_relative"] < 1.0e-10
    )
    key = "36_0.00125_2_0.02_35_96_0.001.csv"
    orig = replay["runs"][key]["summary"]["1.0"]
    assert abs(data["conservative"]["thresholds"]["1.0"]["R"] - orig["rem"]) < 1e-14
    assert data["shifted"]["thresholds"]["1.0"]["R"] > 0
    for n in (48, 64, 96, 128):
        p, q = [data[f"n{n}_h{j}"] for j in (0, 1)]
        for t in (".02", ".1", ".5"):
            t = str(float(t))
            if t not in p["prefixes"]:
                continue
            u = p["prefixes"][t]["thresholds"]["1.0"]
            v = q["prefixes"][t]["thresholds"]["1.0"]
            assert u["R"] > 0 and v["R"] > 0 and abs(u["R"] - v["R"]) < 1e-8
        for half in (0, 1):
            tag = f"n{n}_h{half}"
            rows = read(f"{tag}_m{p['M']}.json")
            for r in rows:
                assert r["flux"] - r["split"]["1.0"]["low"] - 0.75 * r["ang"] > 0
                for m, s in r["split"].items():
                    # Pointwise in time. Metric Cauchy, then the quarter-square estimate.
                    D = r["rad"] + r["ang"]
                    assert s["low"] ** 2 <= s["young"] * D + 1e-11
                    assert abs(s["low"]) <= s["young"] + 0.25 * D + 1e-11
                    assert abs(s["mid"]) <= s["abs_mid"] + 1e-11
            hist = read(tag + "_history.json")
            assert np.all(np.diff([r["U"] for r in hist]) < 0)
    for lane in ["N320-primary", "N320-half", "N352-spatial"]:
        moving = read("moving_" + lane + ".json")
        stored = read(ROOT.parent / (lane + ".json"))
        assert len(stored) == len(moving["rows"]) == 15
        for r, v in zip(moving["rows"], stored, strict=True):
            assert r["sha"] == v["sha"] and r["t"] == v["t"]
            assert r["rad"] <= v["rad"] + 1e-12 and r["ang"] <= v["ang"] + 1e-12
            assert (
                abs(
                    r["corrected_rate"]
                    - r["flux"]
                    + r["low"]
                    + 0.75 * r["ang"]
                    + r["v"]
                )
                < 1e-9
            )
            assert r["low"] ** 2 <= r["price"] * (r["rad"] + r["ang"]) + 1e-8
        for q in ("simpson", "trap"):
            x = moving[q]
            assert abs(x["R"] - x["v"] - x["corrected"]) < 1e-10
            assert (
                abs(x["flux"] - x["Da"] - x["Dr"] - x["v"] - x["delta_E"] - x["defect"])
                < 1e-10
            )
        for c in FACTORS:
            t = [r["t"] for r in stored]
            alt = simpson(
                [
                    r["split"][str(c)]["rate"] + r["split"][str(c)]["mid"]
                    for r in stored
                ],
                x=t,
            )
            assert abs(data[lane]["thresholds"][str(c)]["R"] - alt) < 1e-11
    for m in data["refined"].values():
        assert m["high_tail"] == 0
    print("All stored evidence checks passed.")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        native_check(Path(sys.argv[1]))
    evidence()
