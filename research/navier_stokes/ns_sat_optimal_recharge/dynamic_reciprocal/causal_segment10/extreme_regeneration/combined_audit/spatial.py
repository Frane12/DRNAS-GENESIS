"""Independent frozen-F and own-F checks on archived first-passage fields."""

import hashlib
import io
import itertools
import json
import sys
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(1, str(BASE))
from diagnostic import Mesh, dot, norm

D = (3, 4, 2)
NU = 1e-8
U0 = 100.010016
Z0 = 1348.250064
B = np.sqrt(42633232353520000 / 10**12)
BOOK = json.loads((BASE / "combined_threshold_fall_rise_readback.json").read_text())
LANES = list(BOOK["lanes"])
P, H, S = LANES
TIME = 0.03


def reference(lane):
    return next(
        dict(zip(BOOK["columns"], x, strict=True))
        for x in BOOK["lanes"][lane]
        if x[0] == TIME
    )


def state(folder, lane):
    rec = next(r for r in BOOK["pinned_fields"][lane] if r["t"] == TIME)
    path = folder / (lane + ".zip")
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest() == BOOK["source_zip_SHA256"][lane]
    )
    with zipfile.ZipFile(path) as z:
        a = np.load(io.BytesIO(z.read(rec["file"])))
        u, k = a["u"], a["k"]
        assert (
            hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()
            == rec["sha"]
            == str(a["sha"])
        )
        assert (
            float(a["nu"]) == NU
            and float(a["t"]) == TIME
            and np.all(k % np.array(D) == 0)
        )
    return u, k, rec


def measure(data, n, shift):
    coeff, k, rec = data
    shape = tuple(n // d for d in D)
    assert np.max(np.abs(k)) * 4 < n and all(s % 2 == 0 for s in shape)
    m = Mesh(shape, D, workers=3)
    a = np.zeros((3, *m.l.shape), complex)
    loc = tuple((k[:, j] // d) % shape[j] for j, d in enumerate(D))
    a[(slice(None), *loc)] = coeff * np.exp((2j * np.pi / n) * (k @ np.asarray(shift)))
    u = m.inv(a)
    A = [m.inv(1j * x * a) for x in m.k]
    G = sum(x * y for x, y in zip(A, u))
    g = norm(G)
    gsafe = np.where(g > 0, g, 1.0)
    U = dot(u, u).mean()
    a2 = sum(dot(x, x) for x in A)
    Z = a2.mean()
    assert abs(U - rec["U"]) < 1e-9 and abs(Z - rec["Z_full"]) < 1e-8
    M = rec["M_full"]
    z = 1 + Z / Z0
    F = B / 4 * ((M / Z0) ** 0.4 * z + z**1.25 * (U0 / U) ** 0.25)
    Fc = reference(P)["F"]
    assert abs(F - reference(rec["lane"])["F"]) < 1e-9
    speed = dot(u, u) > U0 * z**0.75
    small = a2 <= Z0
    del a2, a
    e = G / gsafe
    gh = m.fr(G)
    q = m.inv(m.q(gh))
    # Evaluate radial and transverse contributions without nonlocal donor masks.
    b2 = np.zeros_like(g)
    gr2 = np.zeros_like(g)
    tan2 = np.zeros_like(g)
    dr = []
    for kj in m.k:
        dg = m.inv(1j * kj * gh)
        gr = dot(e, dg)
        tr = dg - gr * e
        b2 += dot(
            dg / (B + g) + (np.log1p(g / B) / gsafe - 1 / (B + g)) * tr,
            dg / (B + g) + (np.log1p(g / B) / gsafe - 1 / (B + g)) * tr,
        )
        gr2 += gr * gr
        tan2 += dot(tr, tr)
        dr.append(gr)
    high = b2 > Z0 / U0
    del tr, dg, b2

    # Compare both levels on the same field. Track angular and radial work separately.
    def terms(level):
        active = g > level
        log = np.log1p(np.maximum(g - level, 0) / (B + level))
        radial = active / (B + g)
        angular = log / gsafe
        D_a = NU * np.mean(angular * tan2)
        D_r = NU * np.mean(radial * gr2)
        # One transverse contraction and one radial contraction for each donor.
        vu = np.zeros_like(u)
        vt = np.zeros_like(u)
        vr = np.zeros_like(g)
        va = np.zeros_like(g)
        for j, kj in enumerate(m.k):
            dg = m.inv(1j * kj * gh)
            Bt = angular * (dg - e * dr[j])
            vu += Bt * u[j]
            vt[j] = dot(Bt, u)
            V = 2 * NU * sum(x * x[j] for x in A)
            vr += dot(V, e) * dr[j] * radial
            va += dot(V, Bt)
        del dg, Bt, V
        rho = np.array(dr) * radial
        eu = dot(e, u)
        ru = dot(rho, u)

        def donor(cap):
            if cap is None:
                Y, Q = G, q
            else:
                Y = G * (cap / np.maximum(g, cap))
                Q = m.inv(m.q(m.fr(Y)))
            return eu * dot(Y - Q, rho) - ru * dot(Q, e), dot(Y - Q, vt) - dot(Q, vu)

        full = donor(None)
        lo = donor(B * z**0.2)
        cap = donor(B * z**0.5)
        ans = {
            "F": float(level),
            "q": 0.0,
            "ell": 0.0,
            "mid": 0.0,
            "Da": D_a,
            "Dr": D_r,
        }
        for name, f, l, c, v in zip(
            ("rad", "ang"), full, lo, cap, (vr, va), strict=True
        ):
            flux = f + v
            low = l + small * v
            mid = (~high) * ((~small) * v + np.where(speed, c - l, f - l))
            fast = (~high) * speed * (f - c)
            large = high * (flux - low)
            direct = large + fast
            ans["q"] += flux.mean()
            ans["ell"] += low.mean()
            ans["mid"] += mid.mean()
            ans[name] = {
                "q": flux.mean(),
                "ell": low.mean(),
                "mid": mid.mean(),
                "B_high": large.mean(),
                "bounded_fast": fast.mean(),
                "extreme": direct.mean(),
                "abs_extreme": np.abs(direct).mean(),
            }
        ans["r"] = ans["rad"]["extreme"] + ans["ang"]["extreme"] - 0.75 * D_a
        ans["defect"] = ans["q"] - ans["ell"] - ans["mid"] - 0.75 * D_a - ans["r"]
        assert abs(ans["defect"]) < 1e-11
        ans["nodes"] = g.size
        for key, mask in {
            "active": active,
            "high_B_active": active & high,
            "fast_bounded_active": active & speed & ~high,
            "small_active": active & small,
        }.items():
            ans[key] = int(mask.sum())
        return ans

    fixed = terms(Fc)
    own = fixed.copy() if F == Fc else terms(F)
    return {
        "lane": rec["lane"],
        "shape": shape,
        "n": n,
        "offset_cells": shift,
        "U": U,
        "Z": Z,
        "M": M,
        "F_recomputed": F,
        "F_archive": reference(rec["lane"])["F"],
        "crossings": int(((g > F) != (g > Fc)).sum()),
        "fixed": fixed,
        "own": own,
    }


def main(folder):
    states = {}
    for lane in LANES:
        states[lane] = state(folder, lane)
        states[lane][2]["lane"] = lane
    tests = [
        (P, 432),
        (S, 480),
        (H, 432),
        (P, 480),
        (H, 480),
        (P, 576),
        (S, 576),
        (P, 672),
        (S, 672),
    ]
    plan = [(lane, n, (0.0, 0.0, 0.0)) for lane, n in tests]
    plan += [(lane, 480, (0.25, 0.375, 0.125)) for lane in (P, S)]
    plan += [(S, 480, sh) for sh in itertools.product((0.0, 0.5), repeat=3) if any(sh)]
    dest = HERE / "spatial.json"
    out = []
    for lane, n, shift in plan:
        r = measure(states[lane], n, shift)
        print(
            lane,
            n,
            shift,
            r["fixed"]["r"],
            r["fixed"]["high_B_active"],
            r["fixed"]["fast_bounded_active"],
            flush=True,
        )
        out.append(r)
        dest.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
