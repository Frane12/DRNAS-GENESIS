"""Page-235 split at c=1 against the localized receiving entropy on native fields."""

import hashlib
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
from accepted import LANEMAP, B, d
from diagnostic import Mesh, dot, norm
from scipy.integrate import simpson

from experiment import ROOT


def measure(mesh, a, nu, b, u0, z0, U, Z, Zprime, price):
    # The Galerkin kinetic tangent agrees with -2nu Z by orthogonality.
    z = 1 + Z / z0
    F = 0.25 * b * z**1.25 * (u0 / U) ** 0.25
    Fprime = F * (1.25 * Zprime / (z0 + Z) + 0.5 * nu * Z / U)
    u = mesh.inv(a)
    A = [mesh.inv(1j * k * a) for k in mesh.k]
    G = sum(x * y for x, y in zip(A, u))
    g = norm(G)
    a2 = sum(dot(x, x) for x in A)
    assert abs(a2.mean() - Z) < 1.0e-8 and abs(dot(u, u).mean() - U) < 1.0e-9
    excess = np.maximum(g - F, 0.0)
    log = np.log1p(excess / (F + b))
    E = np.mean((g + b) * log - excess)
    v = Fprime * excess.mean() / (b + F)
    L = G * np.minimum(1, b * z**0.2 / np.maximum(g, b * z**0.2))
    qL = mesh.inv(mesh.q(mesh.fr(L)))
    gh = mesh.fr(G)
    q = mesh.inv(mesh.q(gh))
    e = np.divide(G, g, out=np.zeros_like(G), where=g > 0)
    f = np.divide(log, g, out=np.zeros_like(g), where=g > 0)
    radial = (g > F) / (b + g)
    Dr = Da = flux = low = 0.0
    for j, k in enumerate(mesh.k):
        D = mesh.inv(1j * k * gh)
        gr = dot(e, D)
        Bj = f * D + ((radial - f) * gr) * e
        Dr += nu * np.mean(radial * gr * gr)
        Da += nu * np.mean(f * (dot(D, D) - gr * gr))
        V = 2 * nu * sum(x * x[j] for x in A)
        flux += np.mean(dot(Bj, u * (G[j] - q[j]) - q * u[j] + V))
        low += np.mean(dot(Bj, u * (L[j] - qL[j]) - qL * u[j] + V * (a2 <= z0)))
    assert low <= price + 0.25 * (Dr + Da) + 1.0e-10
    return {
        "F": F,
        "Fprime": Fprime,
        "U": U,
        "Z": Z,
        "Zprime": Zprime,
        "active": (g > F).mean(),
        "E": E,
        "v": v,
        "rad": Dr,
        "ang": Da,
        "flux": flux,
        "low": low,
        "Rrate": flux - low - 0.75 * Da,
        "corrected_rate": flux - low - 0.75 * Da - v,
        "price": price,
    }


def integrate(rows, rule):
    t = [r["t"] for r in rows]

    def I(k):
        return rule([r[k] for r in rows], x=t)

    delta = rows[-1]["E"] - rows[0]["E"]
    return {
        "Dr": I("rad"),
        "Da": I("ang"),
        "v": I("v"),
        "flux": I("flux"),
        "R": I("Rrate"),
        "corrected": I("corrected_rate"),
        "price": I("price"),
        "delta_E": delta,
        "defect": I("flux") - I("ang") - I("rad") - I("v") - delta,
    }


def main(cache):
    prior = json.loads(
        (ROOT.parent.parent / "nemesis_common_pressure_first_record.json").read_text()
    )
    for lane, key in LANEMAP.items():
        path = cache / (lane + ".zip")
        assert hashlib.sha256(path.read_bytes()).hexdigest() == d.PINS[lane]
        saved = json.loads((ROOT.parent / (lane + ".json")).read_text())
        rows = []
        with zipfile.ZipFile(path) as z:
            grid = d.old.Grid(int(json.loads(z.read("status.json"))["N"]))
            dg = d.Diagnostic(grid)
            mesh = Mesh(dg.n, (3, 4, 2))
            for p, old in zip(prior["lanes"][key], saved, strict=True):
                x = d.loadstate(z, grid, p["file"], p)
                assert p["sha"] == old["sha"] and p["t"] == old["t"]
                a = np.zeros((3, *mesh.l.shape), complex)
                a[(slice(None), *dg.idx)] = grid.sparse(x)
                q = measure(
                    mesh,
                    a,
                    d.NU,
                    B,
                    d.U0,
                    d.Z0,
                    p["U"],
                    p["Z"],
                    p["zprime"],
                    old["split"]["1.0"]["young"],
                )
                assert q["rad"] <= old["rad"] + 1e-12 and q["ang"] <= old["ang"] + 1e-12
                rows.append(dict(t=p["t"], sha=p["sha"], **q))
                print(lane, len(rows), q["corrected_rate"], flush=True)
        data = {
            "rows": rows,
            "simpson": integrate(rows, simpson),
            "trap": integrate(rows, np.trapezoid),
        }
        Path("moving_" + lane + ".json").write_text(
            json.dumps(data, indent=1, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
