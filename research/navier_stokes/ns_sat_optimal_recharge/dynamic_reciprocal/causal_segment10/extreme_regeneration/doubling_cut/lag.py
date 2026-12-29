"""Causal inner quadratures in (18)-(19), no clipped-grid products."""

import hashlib
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from fields import HERE, LANES, LATTICE, NU, PINS, REF, Mesh, dot, state


def build(folder, lane):
    archive = folder / (lane + ".zip")
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == PINS[lane]
    refs = REF[LANES[lane]]
    times = np.array([s["t"] for s in refs])
    n = 360
    mesh = Mesh(tuple(n // d for d in LATTICE), LATTICE, 3)
    with zipfile.ZipFile(archive) as z:
        first, k = state(z, refs[0])
        assert n > 3 * np.max(abs(k))
        wt = np.where(k[:, 2] == 0, 1, 2)
        k2 = (k * k).sum(axis=1)
        idx = tuple((k[:, j] // d) % mesh.shape[j] for j, d in enumerate(LATTICE))
        output = []
        for i, ref in enumerate(refs):
            coeff, keys = state(z, ref)
            assert np.array_equal(keys, k)
            c = np.zeros((3, *mesh.l.shape), complex)
            c[(slice(None), *idx)] = coeff
            u = mesh.inv(c)
            G = sum(mesh.inv(1j * kj * c) * v for kj, v in zip(mesh.k, u))
            gh = mesh.fr(G)
            N = (mesh.q(gh) - gh)[(slice(None), *idx)]
            pair = wt * k2**2 * dot(N, coeff.conj()).real
            A_in = np.sum(
                wt
                * k2**2
                * dot(first.conj(), first).real
                * np.exp(-2 * NU * k2 * times[i])
            )
            output.append(
                {
                    "A_in": A_in,
                    "Q": [
                        np.sum(pair * np.exp(-2 * NU * k2 * (t - times[i])))
                        for t in times[i:]
                    ],
                }
            )
    return output


def compare(lane, data):
    raw = json.loads((HERE / (lane + "-480.json")).read_text())["rows"]
    t, Z, dz, a = [np.array([r[k] for r in raw]) for k in ("t", "Z", "Zp", "a")]
    assert np.all(dz > 0) and all(abs(r["M"] - r["Z"]) < 1e-9 for r in raw)
    a_in = NU**4 * np.array([r["A_in"] for r in data]) / Z**3
    table = {}
    for method in (simpson, np.trapezoid):
        # The two-node prefix uses trapezoids in both routines.
        inputs = [0.0]
        for i in range(1, len(t)):
            col = [data[j]["Q"][i - j] for j in range(i + 1)]
            inputs.append(method(col, x=t[: i + 1]))

        def outer(f, method=method):
            return method(f * dz / Z, x=t)

        direct = outer(a - a_in)
        nested = outer(2 * NU**4 * np.array(inputs) / Z**3)
        table[method.__name__] = {
            "total": outer(a),
            "initial": outer(a_in),
            "direct": direct,
            "nested": nested,
            "defect": nested - direct,
        }
    return table


if __name__ == "__main__":
    path = HERE / "lag.json"
    if len(sys.argv) > 1:
        saved = {lane: build(Path(sys.argv[1]), lane) for lane in LANES}
        path.write_text(json.dumps(saved, indent=1, allow_nan=False) + "\n")
    for lane, data in json.loads(path.read_text()).items():
        print(lane, compare(lane, data), flush=True)
