"""Finite consistency tests only. Execute from this directory, without -O."""

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "page235"
sys.path[:0] = [str(OLD), str(HERE.parent)]
from diagnostic import Mesh, dot, norm
from experiment import NU
from measure import expand


def independent_algebra():
    # Weighted exponents of length and time. k = Z/nu^2.
    z, nu, U, A, b = [
        np.array(x) for x in [(3, -2), (2, -1), (5, -2), (1, -2), (1, -2)]
    ]
    k = z - 2 * nu
    assert np.array_equal(k, [-1, 0])
    assert not (4 * nu + A - 3 * z).any()
    assert np.array_equal(2 * nu + 3 * k, b)
    assert np.array_equal(b * 2 + U + z, 2 * (nu + z + np.array([0, -1])))
    assert np.array_equal(3 * nu + 3 * k, nu + A)
    assert np.array_equal(3 * nu + 2 * k, [4, -3])
    # Inverse-power interpolation and the high map bound in exact arithmetic.
    for i in range(1, 151):
        x = Q(i, 10)
        for j in range(1, 81):
            y = Q(j, 10)
            for d in (Q(0), min(x * x, y * y) / 2):
                g = x * x - d
                w = max(x - y, 0)
                assert 0 <= g - w * w and (g - w * w) ** 2 <= 4 * y * y * g
                if x > y:
                    # log((x/y)^2) >= 1-(y/x)^2
                    assert w * w <= g * (1 - (y / x) ** 2)
    for i in range(1, 100):
        r = Q(i, 20)
        X = r * r
        # sqrt(X H) <= X/2 + H/2
        for H in [Q(1, 10), Q(3), Q(7, 4)]:
            assert (X + H) ** 2 / 4 >= X * H


def sample(m, a, nu, b, F, H):
    u = m.inv(a)
    A = [m.inv(1j * k * a) for k in m.k]
    Lu = m.inv(m.l * a)
    G = sum(x * y for x, y in zip(A, u))
    Z = sum(dot(x, x) for x in A).mean()
    U = dot(u, u).mean()
    pal = dot(Lu, Lu).mean()
    P = -dot(Lu, G).mean()
    # Independent covariant cubic expression via the strain determinant.
    S = np.array(A)
    S = (S + S.swapaxes(0, 1)) * 0.5
    det = (
        S[0, 0] * S[1, 1] * S[2, 2]
        + 2 * S[0, 1] * S[0, 2] * S[1, 2]
        - S[0, 0] * S[1, 2] ** 2
        - S[1, 1] * S[0, 2] ** 2
        - S[2, 2] * S[0, 1] ** 2
    )
    bet = abs(P + 4 * det.mean())
    assert bet < 2e-12
    del S, det
    g = norm(G)
    e = G / np.where(g > 0, g, 1)
    w = np.maximum(np.sqrt(g + b) - np.sqrt(H + b), 0)
    hi = w * w * e
    lo = G - hi
    hi_work = -dot(Lu, hi).mean()
    lo_work = -dot(Lu, lo).mean()
    assert abs(P - hi_work - lo_work) < 2e-12
    assert np.max(dot(lo, lo) - 4 * (b + H) * g) < 1e-10
    assert abs(lo_work) <= 0.5 * nu * pal + 2 * (H + b) * np.sqrt(U * Z) / nu + 1e-12
    gh = m.fr(G)
    log = np.log1p(np.maximum(g - F, 0) / (F + b))
    rad = ang = cross = ibp = 0.0
    for j, k in enumerate(m.k):
        d = m.inv(1j * k * gh)
        dg = dot(e, d)
        de = (d - e * dg) / np.where(g > 0, g, 1)
        rad += nu * np.mean((g > F) * dg**2 / (g + b))
        ang += nu * np.mean(g * log * dot(de, de))
        wedge = np.cross(e, d, axis=0)
        cross += nu * np.mean(log * dot(wedge, wedge) / np.where(g > 0, g, 1))
        grad_hi = e * (w * dg / np.sqrt(g + b)) + w * w * de
        ibp -= dot(A[j], grad_hi).mean()
    assert abs(ang - cross) < 1e-12
    return {
        "U": U,
        "Z": Z,
        "pal": pal,
        "prod": P,
        "zprime": 2 * (P - nu * pal),
        "betchov": bet,
        "high": hi_work,
        "low": lo_work,
        "rad": rad,
        "ang": ang,
        "cross_error": abs(ang - cross),
        "polar_minus_direct": ibp - hi_work,
    }


def periodic_obstruction():
    # u=(sin y,0,sin x-c cos x sin y), c=1.
    m = Mesh((32,) * 3)
    x, y, _ = np.mgrid[:32, :32, :32] * (2 * np.pi / 32)
    a = m.fr(np.array([np.sin(y), np.zeros_like(x), np.sin(x) - np.cos(x) * np.sin(y)]))
    row = sample(m, a, 0.01, 0.125, 0.0, 0.0)
    assert abs(row["prod"] - 0.25) < 1e-13 and abs(row["ang"]) < 1e-20
    assert abs(row["pal"] - 2) < 1e-13 and abs(row["zprime"] - 0.46) < 1e-13
    return row


def seed35(cache, n, half, m0, grids):
    name = f"n{n}_h{half}"
    history = json.loads((OLD / (name + "_history.json")).read_text())
    rows = json.loads((OLD / (name + f"_m{m0}.json")).read_text())
    M = 0.0
    i = 0
    out = []
    for h in history:
        M = max(M, h["Z"])
        if not h["save"]:
            continue
        row = rows[i]
        i += 1
        assert h["t"] == row["t"]
        if h["t"] not in (0.0, 0.005, 0.02, 0.1, 0.2, 0.4):
            continue
        X = M / history[0]["Z"]
        L = 1 + np.log(X)
        H = row["b"] * X**1.5 * L * np.sqrt(history[0]["U"] / h["U"])
        F = H * np.exp(1 - np.sqrt(L))
        a = np.load(cache / f"{name}_{round(800 * h['t'])}.npy")
        for size in grids:
            v = sample(Mesh((size,) * 3), expand(a, size), NU, row["b"], F, H)
            for field in ("U", "Z"):
                assert abs(v[field] - row[field]) < 1e-10
            if size == m0:
                assert v["ang"] <= row["ang"] + 1e-12 and v["rad"] <= row["rad"] + 1e-12
            out.append(
                dict(
                    n=n,
                    half=half,
                    m=size,
                    t=h["t"],
                    X=X,
                    F=F,
                    H=H,
                    sampled_rise=bool(M == h["Z"] and v["zprime"] > 0),
                    **v,
                )
            )
    return out


if __name__ == "__main__":
    independent_algebra()
    print("Periodic obstruction", periodic_obstruction(), flush=True)
    if len(sys.argv) > 1:
        data = []
        for n, m, grids in [(48, 64, [64, 96, 128]), (64, 90, [90, 128])]:
            for half in (0, 1):
                data.extend(seed35(Path(sys.argv[1]), n, half, m, grids))
        (HERE / "samples.json").write_text(
            json.dumps(data, indent=1, allow_nan=False) + "\n"
        )
    data = json.loads((HERE / "samples.json").read_text())
    assert len(data) == 60
    for field in ("betchov", "cross_error", "polar_minus_direct"):
        print(field, max(abs(row[field]) for row in data))
    for row in data:
        if row["half"] and row["t"] == 0.4:
            print(
                row["n"],
                row["m"],
                *[row[k] for k in ("zprime", "rad", "ang", "polar_minus_direct")],
            )
