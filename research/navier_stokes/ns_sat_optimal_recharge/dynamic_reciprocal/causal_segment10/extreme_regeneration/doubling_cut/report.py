"""Offline replay of the integral ledger. All quadratures use physical time."""

import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

HERE = Path(__file__).resolve().parent
K = 1.0e29
NU = 1.0e-8
DLOG = np.log(2.0)
Z0 = 1348.250064
TESTS = ("N320-primary-480", "N320-half-480", "N352-spatial-480", "N320-primary-432")


def price(v, B):
    C, F = v["C"], v["F"]
    w = v["w"]
    a = v["a"]
    z = v["Z"]
    diff = v["pstar"] - a
    assert abs(z - v["M"]) <= 1e-12 * v["M"] and diff > 0
    d = F["Dr"] + 0.25 * F["Da"]
    D = C["Dr"] + C["Da"]
    delta = D - C["visc"]
    ratio = C["r"]
    k = C["k"]
    mu = NU * ratio / (1 - k)
    # This branch of C is independent of the current nonrecord Z.
    raw = w * (C["q"] - D + d - C["v"])
    nb1 = w * (d + (ratio - 1) * delta + C["perp"] - C["v"])
    nb2 = w * (d + (ratio / (1 - k) - 1) * delta + C["kinetic"] + C["tangent"] - C["v"])
    # Measured algebraic defects, including the two IBPs amplified by the centering.
    adv = C["q"] - C["visc"] - C["hV"]
    diffL = NU * C["LV"] - delta
    diffU = C["uV"] + 2 * C["LC"]
    corr1 = w * (adv + ratio * diffL)
    corr2 = w * (adv + mu / NU * diffL + mu * z / v["U"] * diffU)
    assert abs(raw - nb1 - corr1) < 1e-9 and abs(raw - nb2 - corr2) < 1e-9
    beta = (1 - k) / ratio
    mismatch = w * (1 - 1 / ratio) * (C["q"] - C["visc"])
    projection = w * k / ratio * (C["q"] - C["visc"])
    stable = (
        w * (d - C["v"])
        + mismatch
        + projection
        + beta * w * (C["kinetic"] + C["tangent"])
    )
    assert abs(raw - stable - beta * corr2) < 2e-12
    dH = w * (C["q"] - D - C["v"] - F["q"] + F["Dr"] + F["Da"] + F["v"])
    g = w * (F["q"] - 0.75 * F["Da"] - F["v"] - F["m"])
    assert abs(g - raw + dH + w * F["m"]) < 1e-10
    assert abs(F["q_material"] - 0.75 * F["Da"] - F["v"] - F["K"]) < 1e-9
    return {
        "t": v["t"],
        "rate": diff,
        "rel": ratio,
        "low": bool(diff <= DLOG / B),
        "strong": bool(diff >= DLOG / (4 * K)),
        "clock": v["clock"],
        "growth": diff * v["clock"],
        "input": v["signed"],
        "wdf": w * d,
        "mem": -v["wp"] * F["E"],
        "pm": w * F["m"],
        "wtensor": w * F["q"],
        "wmotion": -w * F["v"],
        "wang": -0.75 * w * F["Da"],
        "gamma": g,
        "gamma_material": w * (F["K"] - F["m"]),
        "G_C": raw,
        "Hprime_w": dH,
        "NB1": nb1,
        "NB2": nb2,
        "nb2_centered": w * (ratio / (1 - k) - 1) * delta,
        "nb2_kinetic": w * C["kinetic"],
        "nb2_tangent": w * C["tangent"],
        "nb2_motion": -w * C["v"],
        "nb2_adv_error": w * adv,
        "nb2_L_error": w * mu / NU * diffL,
        "nb2_U_error": w * mu * z / v["U"] * diffU,
        "nb2_corrected": nb2 + corr2,
        "nb1_corrected": nb1 + corr1,
        "stable": stable,
        "mismatch": mismatch,
        "projection": projection,
        "stable_kinetic": w * beta * C["kinetic"],
        "stable_tangent": w * beta * C["tangent"],
        "stable_defect": raw - stable,
        "rel_clock": v["clock"] * (0.5 <= ratio <= 1.5),
        "rel_g": g * (0.5 <= ratio <= 1.5),
    }


def dense(lane, B):
    with gzip.open(HERE.parent / "combined_audit" / "samples.csv.gz", "rt") as f:
        rows = [r for r in csv.DictReader(f) if r["lane"] == "accepted/" + lane]
    t, z, M = [np.array([float(r[k]) for r in rows]) for k in ("t", "Z", "M")]
    assert np.all(np.diff(z) > 0) and np.all(abs(M - z) < 1e-9)
    assert abs(simpson(z**2 / NU**3, x=t) / B - 1) < 1e-12
    tang = [r for r in rows if r["Zp"]]
    t, z, dz = [np.array([float(r[k]) for r in tang]) for k in ("t", "Z", "Zp")]
    assert np.all(dz > 0)
    p = NU**3 * dz / (2 * z**3)
    low = p <= DLOG / B
    return {
        "count": len(t),
        "min_p_a": p.min(),
        "max_p_a": p.max(),
        "growth": simpson(dz / (2 * z), x=t),
        "B": simpson(z**2 / NU**3, x=t),
        "low_B_fraction": np.trapezoid(low * z**2 / NU**3, x=t)
        / np.trapezoid(z**2 / NU**3, x=t),
        "low_growth_fraction": np.trapezoid(low * dz / z, x=t)
        / np.trapezoid(dz / z, x=t),
        "mixed_brackets": [
            [t[i], t[i + 1]] for i in np.flatnonzero(low[1:] != low[:-1])
        ],
    }


def table(name):
    data = json.loads((HERE / (name + ".json")).read_text())
    rows = data["rows"]
    assert len(rows) == 15
    B = data["B_native"]
    vals = [price(v, B) for v in rows]
    t = np.array([v["t"] for v in vals])
    assert np.all(np.diff(t) > 0)
    low = np.array([v["low"] for v in vals])
    keys = list(vals[0])[5:]
    v = np.array([[r[k] for k in keys] for r in vals])
    first, last = rows[0], rows[-1]
    edge = last["w"] * last["F"]["E"] - first["w"] * first["F"]["E"]
    assert abs(data["old2"] + data["fresh2"] + data["cross"] - data["Zb"]) < 1e-8
    assert abs(last["pairing"] - first["pairing"] - data["signed_endpoint"]) < 1e-9
    assert last["t"] == data["bracket"]["refined_right"]
    assert data["bracket"]["refined_Zleft"] < 2 * Z0 <= data["Zb"]

    def quadrature(method):
        def calc(mask):
            integrals = method(v * mask[:, None], x=t, axis=0)
            return dict(zip(keys, integrals, strict=True))

        total = calc(np.ones(len(t)))
        total["balance"] = edge + total["mem"] + total["wdf"] - total["pm"]
        total["defect"] = total["gamma"] - total["balance"]
        total["material_defect"] = total["gamma_material"] - total["balance"]
        total["input_defect"] = total["input"] - data["signed_endpoint"]
        total["H_defect"] = total["Hprime_w"] - (
            last["w"] * last["C"]["EC_gap"]
            - first["w"] * first["C"]["EC_gap"]
            - method(np.array([r["wp"] * r["C"]["EC_gap"] for r in rows]), x=t)
        )
        parts = [calc(low), calc(~low)]
        for k in keys:
            assert np.isclose(
                parts[0][k] + parts[1][k], total[k], atol=1e-10, rtol=1e-12
            )
        return {"total": total, "low": parts[0], "rest": parts[1]}

    out = {
        "lane": data["lane"],
        "n": data["n"],
        "t0": t[0],
        "t1": t[-1],
        "bracket": data["bracket"],
        "B": B,
        "full_native": B,
        "native_trap": data["B_trap"],
        "fast": bool(B <= K),
        "signed_endpoint": data["signed_endpoint"],
        "old2": data["old2"],
        "fresh2": data["fresh2"],
        "cross": data["cross"],
        "minimum": (np.sqrt(2) - 1) * np.sqrt(Z0),
        "edge": edge,
        "threshold": DLOG / B,
        "min_ratio": min(r["rel"] for r in vals),
        "max_ratio": max(r["rel"] for r in vals),
        "min_pressure": min(r["pressure_norm"] for r in rows),
        "dense": dense(data["lane"], B),
        "mixed": [[t[i], t[i + 1]] for i in np.flatnonzero(low[1:] != low[:-1])],
        "simpson": quadrature(simpson),
        "trapezoid": quadrature(np.trapezoid),
    }
    return out, vals


def main():
    report = {}
    with (HERE / "rates.csv").open("w") as f:
        writer = None
        for name in TESTS:
            report[name], vals = table(name)
            if writer is None:
                writer = csv.DictWriter(
                    f, fieldnames=["test", *vals[0]], lineterminator="\n"
                )
                writer.writeheader()
            for v in vals:
                writer.writerow(dict(test=name, **v))
    assert len({r["fast"] for r in report.values()}) == 1
    result = {"K": K, "lanes": report}
    (HERE / "report.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    for test, r in report.items():
        s = r["simpson"]
        print(
            test,
            r["B"],
            s["total"]["input"],
            s["total"]["gamma"],
            s["total"]["balance"],
            s["low"]["gamma"],
        )


if __name__ == "__main__":
    main()
