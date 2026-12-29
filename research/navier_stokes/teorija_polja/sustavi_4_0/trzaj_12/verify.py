"""Recompute the signed identities from the compact data without downloading fields."""

import gzip
import json
import tempfile
from pathlib import Path

import numpy as np

from ledger import heat, integral, prefix, read, zeros
from material import reconcile

d = Path(__file__).resolve().parent / "data"
report = json.loads((d / "summary.json").read_text())
h = read(d / "history.csv.gz")
s = read(d / "sources.csv.gz")
assert len(h) == 5580 and np.array_equal(h.k, s.k) and np.all(np.diff(h.t) > 0)


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=1e-10, atol=2e-12)


check(h.Y, s.P - s.D)
check(h.Ydot, s.Pdot - s.Ddot)
check(
    h.Ydot,
    s.stretch
    + s.pressure
    + s.visc_omega
    + s.visc_strain
    + s.R_center
    + s.R_mac
    - s.Ddot,
)
check(h.LuJ_upper, h.Ydot - h.grad_v2_lower)
check(s.residual_Y, h.Y - h.Y[0] - integral(h.Ydot, h.t))
assert np.count_nonzero(h.LuJ_upper < 0) == report["archive"]["negative_jerk_bound"]
for tag in ["main", "half"]:
    a = read(d / (tag + "_jet.csv.gz"))
    r = read(d / (tag + "_prefixes.csv.gz"))
    assert np.array_equal(a.k, r.k) and np.all(np.diff(a.t) > 0)
    check(a.Ydot, a.LuJ + a.grad_v2)
    assert np.max(a.jet_resid) < 1e-12
    m = read(d / (tag + "_material.csv.gz"))
    g = read(d / (tag + "_residual.csv.gz"))
    for name, val in reconcile(a, m, r).items():
        check(val, g[name])
    assert np.all(a.vJ < 0)
    assert np.all(r.JF2[1:] < 0)
    for key in [
        "Gamma",
        "via_JF2",
        "via_direct",
        "via_storage",
        "raw_Gamma",
        "ctr_Gamma",
    ]:
        assert np.all(g[key][1:] < 0)
    peak = np.argmax(g.Gamma - np.minimum.accumulate(g.Gamma))
    start = np.argmin(g.Gamma[: peak + 1])
    print(
        tag, "recovery", int(g.k[start]), int(g.k[peak]), g.Gamma[peak] - g.Gamma[start]
    )
    if tag == "main":
        assert a.k[np.argmax(r.int_Aj - r.Q)] == 288
        assert np.all(a.active[a.k >= 456] == 0)
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        rows, _ = prefix(a, root, tag)
        for key, data in rows.items():
            check(data, r[key])
        (root / (tag + ".heat.csv")).write_bytes(
            gzip.decompress((d / (tag + "_pairs.csv.gz")).read_bytes())
        )
        actual = heat(root, a, tag)
        for method, items in actual.items():
            for name, val in items.items():
                np.testing.assert_allclose(
                    val, report[tag]["heat"][method][name], rtol=2e-10, atol=1e-23
                )
    print(
        tag,
        len(a),
        "peak signed brake at",
        a.t[np.argmin(a.LuJ)],
        "JF2 - direct",
        r.JF2_error[-1],
    )
for sub in (1, 2):
    a = read(d / f"focus{sub}.csv")
    check(a.Ydot, a.LuJ + a.grad_v2)
    assert np.all(np.diff(a.k) == 1)
    check(zeros(a.LuJ, a.t, a.k)[0]["t"], report[f"focus{sub}"][0]["t"])
for fn in ["tangent.csv", "tangent_tail.csv"]:
    g = read(d / fn)
    check(g.LuJ, g.LuJ_adv + g.LuJ_pressure + g.LuJ_visc_donor + g.LuJ_visc)
    check(g.Ydot, g.LuJ + g.grad_v2)
    check(g.vJ, g.strain - 0.004 * g.grad_v2)
print("Reproduced scalar, jerk, heat, and continuum tangent identities")
