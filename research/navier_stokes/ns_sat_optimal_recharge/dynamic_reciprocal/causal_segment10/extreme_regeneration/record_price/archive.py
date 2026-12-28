"""Read the 45 approved first-doubling states. No new evolution or acceptance."""

import csv
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from accepted import LANEMAP, B, d
from diagnostic import Mesh, dot, norm


def gates(U, Z, M, Zp):
    X = M / d.Z0
    L = 1 + np.log(X)
    z = 1 + Z / d.Z0
    el = max(Zp, 0) / Z if abs(Z - M) < 1e-9 else 0.0
    kin = d.NU * Z / U
    heat1 = B / 4 * X**0.4 * z
    heat2 = B / 4 * z**1.25 * (d.U0 / U) ** 0.25
    rise = Zp / (d.Z0 + Z)
    H = B * X**1.5 * L * np.sqrt(d.U0 / U)
    Fs = H * np.exp(1 - np.sqrt(L))
    return {
        "heat": (
            heat1 + heat2,
            heat1 * (0.4 * el + rise) + heat2 * (1.25 * rise + 0.5 * kin),
            0.25,
        ),
        "H": (H, H * ((1.5 + 1 / L) * el + kin), 0.25),
        "Fs": (
            Fs,
            Fs * ((1.5 + 1 / L - 0.5 / np.sqrt(L)) * el + kin),
            0.25 / np.sqrt(L),
        ),
    }


def assess(a, idx, m, p, M, old):
    nu = d.NU
    u = m.inv(a)
    A = [m.inv(1j * k * a) for k in m.k]
    G = sum(x * y for x, y in zip(A, u))
    g = norm(G)
    a2 = sum(dot(x, x) for x in A)
    Z = a2.mean()
    U = dot(u, u).mean()
    assert abs(p["U"] - U) < 1e-9 and abs(p["Z"] - Z) < 1e-8
    gh = m.fr(G)
    qh = m.q(gh)
    q = m.inv(qh)
    # Native Galerkin velocity tangent on the archived support.
    keep = (slice(None), *idx)
    at = np.zeros_like(a)
    at[keep] = (qh - gh - nu * m.l * a)[keep]
    ut = m.inv(at)
    Zp = 2 * dot(ut, m.inv(m.l * a)).mean()
    assert abs(Zp - p["zprime"]) < 1e-6
    Gt = sum(x * y + m.inv(1j * k * at) * v for x, y, k, v in zip(A, ut, m.k, u))
    e = np.divide(G, g, out=np.zeros_like(G), where=g > 0)
    gt = dot(e, Gt)
    cap = B * (1 + Z / d.Z0) ** 0.2
    low = G * (cap / np.maximum(g, cap))
    ql = m.inv(m.q(m.fr(low)))
    del at, ut, Gt, qh
    rows = {}
    coeff = {}
    for key, (F, Fp, beta) in gates(U, Z, M, Zp).items():
        excess = np.maximum(g - F, 0.0)
        log = np.log1p(excess / (F + B))
        drift = Fp * excess.mean() / (B + F)
        rows[key] = {
            "F": F,
            "Fp": Fp,
            "beta": beta,
            "v": drift,
            "active": (g > F).mean(),
            "E": np.mean((g + B) * log - excess),
            "Et": np.mean(gt * log) - drift,
            "rad": 0.0,
            "ang": 0.0,
            "flux": 0.0,
            "low": 0.0,
        }
        coeff[key] = (
            (g > F) / (B + g),
            np.divide(log, g, out=np.zeros_like(g), where=g > 0),
        )
    for j, k in enumerate(m.k):
        D = m.inv(1j * k * gh)
        gr = dot(e, D)
        tangent = dot(D, D) - gr * gr
        V = 2 * nu * sum(x * x[j] for x in A)
        full = u * (G[j] - q[j]) - q * u[j] + V
        lo = u * (low[j] - ql[j]) - ql * u[j] + V * (a2 <= d.Z0)
        for key, (r, f) in coeff.items():
            Bcol = f * D + ((r - f) * gr) * e
            row = rows[key]
            row["rad"] += nu * np.mean(r * gr * gr)
            row["ang"] += nu * np.mean(f * tangent)
            row["flux"] += dot(Bcol, full).mean()
            row["low"] += dot(Bcol, lo).mean()
    for row in rows.values():
        assert row["rad"] <= old["rad"] + 1e-12 and row["ang"] <= old["ang"] + 1e-12
        row["Q"] = row["flux"] - row["low"] - (1 - row["beta"]) * row["ang"] - row["v"]
        row["weighted"] = row["Q"] / (1 + np.log(M / d.Z0))
        row["full_rate"] = row["flux"] - row["v"] - row["rad"] - row["ang"]
        row["instant_defect"] = row["full_rate"] - row["Et"]
        row["price"] = old["split"]["1.0"]["young"] * B / ((B + row["F"]) * row["beta"])
        assert (
            abs(row["low"])
            <= np.sqrt(row["price"] * row["beta"] * (row["ang"] + row["rad"])) + 1e-9
        )
    return {"t": p["t"], "sha": p["sha"], "Z": Z, "M": M, "U": U, "Zp": Zp, **rows}


def reduce_rows(rows, key, rule):
    a = [x[key] for x in rows]
    delta = a[-1]["E"] - a[0]["E"]
    values = {
        k: rule([x[k] for x in a], x=[x["t"] for x in rows])
        for k in (
            "rad",
            "ang",
            "flux",
            "low",
            "price",
            "v",
            "Q",
            "weighted",
            "full_rate",
            "Et",
            "instant_defect",
        )
    }
    values["delta"] = delta
    values["time_defect"] = values["Et"] - delta
    values["combined_defect"] = values["full_rate"] - delta
    return values


def run(cache):
    prior = json.loads(
        (HERE.parents[1] / "nemesis_common_pressure_first_record.json").read_text()
    )
    output = {}
    for lane, key in LANEMAP.items():
        path = cache / (lane + ".zip")
        assert hashlib.sha256(path.read_bytes()).hexdigest() == d.PINS[lane]
        saved = json.loads((HERE.parent / (lane + ".json")).read_text())
        rows = []
        with zipfile.ZipFile(path) as z:
            grid = d.old.Grid(int(json.loads(z.read("status.json"))["N"]))
            dg = d.Diagnostic(grid)
            m = Mesh(dg.n, (3, 4, 2), workers=2)
            hist = list(
                csv.DictReader(io.StringIO(z.read("history_native.csv").decode()))
            )
            maxima = {r["sha"]: float(r["record"]) for r in hist}
            for p, old in zip(prior["lanes"][key], saved, strict=True):
                x = d.loadstate(z, grid, p["file"], p)
                assert p["sha"] == old["sha"] and p["t"] == old["t"]
                a = np.zeros((3, *m.l.shape), complex)
                a[(slice(None), *dg.idx)] = grid.sparse(x)
                rows.append(assess(a, dg.idx, m, p, maxima[p["sha"]], old))
                print(lane, len(rows), rows[-1]["Fs"]["Q"], flush=True)
        output[lane] = {"rows": rows}
        for name, rule in [("simpson", simpson), ("trap", np.trapezoid)]:
            output[lane][name] = {
                k: reduce_rows(rows, k, rule) for k in ("heat", "H", "Fs")
            }
        (HERE / "archive.json").write_text(
            json.dumps(output, indent=1, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
