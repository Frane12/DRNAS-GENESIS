"""Independent quadratures, masks, record weights and signed-gap unit checks."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from history import recheck
from spatial import BOOK, HERE, U0, Z0, H, P, S, reference


def quad(rows):
    t = np.array([r["t"] for r in rows])
    assert len(rows) == 15 and np.min(np.diff(t)) > 0.0
    # Quadratic interpolation, including the short two final intervals.
    weights = np.zeros(len(t))
    for i in range(0, len(t) - 1, 2):
        width = t[i + 2] - t[i]
        x = (t[i + 1] - t[i]) / width
        weights[i : i + 3] += (
            width * np.array([3 - 1 / x, 1 / (x * (1 - x)), 3 - 1 / (1 - x)]) / 6
        )
    vals = np.array(
        [
            [r["w"] * r["r_F"], -r["w"] * r["v_F"], r["w"] * (r["r_F"] - r["v_F"])]
            for r in rows
        ]
    )
    a = weights @ vals
    assert np.max(abs(a - simpson(vals, x=t, axis=0))) < 2e-13
    return {"simpson": a.tolist(), "trap": np.trapezoid(vals, x=t, axis=0).tolist()}


def split_gap(g, F, C, b, nu, rad2, transverse2):
    # rad2=|grad g|^2, transverse2=g^2 |grad e|^2.
    layer = (g > F) & (g <= C)
    top = g > C
    angular = transverse2 / np.where(g > 0, g, 1.0)
    return nu * np.array(
        [
            np.mean(layer * rad2 / (g + b)),
            np.mean(layer * angular * np.log((g + b) / (F + b))),
            np.mean(top * angular) * np.log((C + b) / (F + b)),
        ]
    )


def algebra():
    rng = np.random.default_rng(413)
    for _ in range(200):
        F = rng.uniform(0.25, 1.0)
        C = F + rng.uniform(0.0, 2.0)
        b = 0.71
        g = np.r_[rng.random(125) * 4.0, 0.0, F, C]
        d, t = rng.random((2, g.size))
        d[-3:] = 0.0
        t[-3] = 0.0
        nu = 0.13

        def by_level(f, g=g, b=b, nu=nu, d=d, t=t):
            log = np.log1p(np.maximum(g - f, 0.0) / (b + f))
            return nu * np.array(
                [
                    np.mean(d * (g > f) / (g + b)),
                    np.mean(t * log / np.maximum(g, 1e-20)),
                ]
            )

        gap = split_gap(g, F, C, b, nu, d, t)
        np.testing.assert_allclose(
            [gap[0], sum(gap[1:])], by_level(F) - by_level(C), atol=2e-15
        )
        assert np.min(gap) >= 0 and not np.any(split_gap(g, F, F, b, nu, d, t))
    # Primitive with zero boundary at contact and a nonzero incomplete-trough edge.
    for y, X in [(1.0, 1.0), (0.8, 2.0), (0.25, 50.0), (4.0, 25.0), (100.0, 100.0)]:
        cutoff = ((1 + np.log(X)) * X**0.4) ** (1 / 3)

        def primitive(v, cutoff=cutoff):
            r = v / cutoff
            return 2 / 3 * (min(1, r) ** 1.5 - 1) + np.log(max(1, r))

        def theta(v, cutoff=cutoff):
            return min(1.0, (v / cutoff) ** 1.5)

        step = 1e-6
        numeric = (primitive(y * np.exp(step)) - primitive(y * np.exp(-step))) / (
            2 * step
        )
        assert abs(numeric - theta(y)) < 1e-6 and primitive(y) <= primitive(X)
    # Summation by parts for an artificial storage history, with unfinished cut.
    ell = np.array([0.0, 0.3, 0.3, 0.3, 0.3, 0.6, 0.6, 0.6])
    w = 1 / (1 + ell)
    de = np.array([0.0, 0.0, 3.0, 1.0, 0.0, 0.0, 0.5, 2.0])
    for n in (5, 8):
        x, y = w[:n], de[:n]
        memory = y[1:] @ np.diff(x)
        assert memory == 0.0
        assert abs(x[:-1] @ np.diff(y) - (x[-1] * y[-1] - x[0] * y[0] - memory)) < 1e-14


def read(folder=None):
    rows = json.loads((HERE / "spatial.json").read_text())
    common = json.loads((HERE / "common.json").read_text())
    original = {}
    for lane, rs in BOOK["lanes"].items():
        original[lane] = [dict(zip(BOOK["columns"], r, strict=True)) for r in rs]
    if folder is not None:
        for lane, tag in zip((P, H, S), ("Primary", "half", "spatial"), strict=True):
            raw = json.loads((folder / f"replay_{tag}.json").read_text())
            for v, ref in zip(raw["rows"], original[lane], strict=True):
                for key in (
                    "t",
                    "F",
                    "Fprime",
                    "flux",
                    "low",
                    "mid",
                    "r_F",
                    "v_F",
                    "Da",
                    "Dr",
                ):
                    np.testing.assert_allclose(v[key], ref[key], atol=1e-10, rtol=1e-12)
    out = {"original": quad(original[P])}
    np.testing.assert_allclose(
        out["original"]["simpson"],
        [0.002307823241695, -1.690638829730422, -1.688331006488727],
        atol=1e-13,
        rtol=0.0,
    )
    assert len(rows) == 18
    assert set(common) == {P, H, S}

    def at(lane, n):
        return next(
            v
            for v in rows
            if v["n"] == n and v["lane"] == lane and not any(v["offset_cells"])
        )

    gate = 5.0e-7
    d = at(S, 480)
    for mode in ("fixed", "own"):
        p = at(P, 432)[mode]
        delta = {k: d[mode][k] - p[k] for k in ("q", "ell", "mid", "Da", "r")}
        assert abs(delta["r"]) / max(1.0, abs(d[mode]["r"])) > gate
        assert abs(at(H, 432)[mode]["r"] - p["r"]) < gate
        assert abs(at(P, 480)[mode]["r"] - d[mode]["r"]) < gate
        assert [p["high_B_active"], d[mode]["high_B_active"]] == [192, 960]
        out["native_delta_" + mode] = delta
    assert d["F_archive"] == at(P, 432)["F_archive"]
    assert abs(at(S, 672)["own"]["r"] - d["own"]["r"]) > gate
    strict = json.loads(
        (
            HERE.parents[1] / "NEMESIS_REFINED_FIRST_DOUBLING_STRICT_MATCHED.json"
        ).read_text()
    )
    out["H2_at_003"] = {
        lane: strict["pairs"][lane]["per_sample"]["sample_03000000.npz"]
        for lane in (H, S)
    }
    assert strict["gate"] and max(out["H2_at_003"].values()) < 1e-6
    for v in rows:
        a = v["own"]
        assert v["crossings"] == 0 and a["fast_bounded_active"] == 0
        rec = next(t for t in BOOK["pinned_fields"][v["lane"]] if t["t"] == 0.03)
        assert abs(v["Z"] / Z0 - (rec["Z_full"] / 2) / 674.125032) < 1e-12
        assert abs(v["M"] / Z0 - (rec["M_full"] / 2) / 674.125032) < 1e-12
        assert abs(v["U"] - U0) < 1e-5
        for mode in ("fixed", "own"):
            a = v[mode]
            assert abs(a["q"] - a["ell"] - a["mid"] - 0.75 * a["Da"] - a["r"]) < 1e-11
            assert (
                abs(a["r"] - a["rad"]["B_high"] - a["ang"]["B_high"] + 0.75 * a["Da"])
                < 1.0e-12
            )
        if not any(v["offset_cells"]) and v["n"] == (480 if v["lane"] == S else 432):
            ref = reference(v["lane"])
            for k, old in zip(
                ("q", "ell", "mid", "Da", "r"),
                ("flux", "low", "mid", "Da", "r_F"),
                strict=True,
            ):
                assert abs(a[k] - ref[old]) < 1e-10
    for lane, rs in common.items():
        assert len(rs) == 15
        for a, b in zip(rs, common[P], strict=True):
            assert abs(a["t"] - b["t"]) < 1e-10
            assert abs(a["flux_split_defect"]) < 1e-11
            assert abs(a["M"] - a["Z"]) < 1e-9 and a["Fprime"] > 0
        test = next(x for x in rs if x["t"] == 0.03)
        other = next(
            x
            for x in rows
            if x["n"] == 480 and x["lane"] == lane and not any(x["offset_cells"])
        )
        assert abs(test["r_F"] - other["own"]["r"]) < 1e-12
        out[lane] = quad(rs)
        out[lane]["max_r_delta_vs_primary"] = max(
            abs(a["r_F"] - b["r_F"]) for a, b in zip(rs, common[P], strict=True)
        )
        assert out[lane]["max_r_delta_vs_primary"] < gate
    out["half_shift_mean"] = np.mean(
        [
            x["own"]["r"]
            for x in rows
            if x["lane"] == S and x["n"] == 480 and set(x["offset_cells"]) <= {0.0, 0.5}
        ]
    )
    out["max_fixed_own"] = max(abs(x["own"]["r"] - x["fixed"]["r"]) for x in rows)
    d = recheck()
    for item in d.values():
        assert (
            not item["departure_return_indices"]
            and item["negative_increments"] == item["negative_tangents"] == 0
        )
    out["rows"] = sum(x["count"] for x in d.values())
    out["tangents"] = sum(x["tangents"] for x in d.values())
    return out


if __name__ == "__main__":
    algebra()
    print(json.dumps(read(Path(sys.argv[1]) if len(sys.argv) > 1 else None), indent=2))
