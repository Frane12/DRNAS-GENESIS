"""Instantaneous full NS derivatives at the accepted periodic states, volume means."""

import hashlib
import json
import sys
import time
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from fields import LANES, LATTICE, NU, PINS, REF, B, Mesh, dot, norm, state


def heat(mesh, n, nt, c, initial, idx, t, later):
    """JF3 from Fourier coefficients. B^2 keeps all modes of N, not just u's."""
    l = mesh.l
    wt = np.full(l.shape[-1], 2.0)
    wt[0] = wt[-1] = 1.0
    shell = l.astype(int).ravel()
    gram = np.bincount(shell, (wt * l**2 * dot(n, n.conj()).real).ravel())
    freq = np.arange(len(gram))
    u, L = c[:, *idx], l[idx]
    w = wt[idx[-1]] * L**2
    b = n[:, *idx]
    force = nt[:, *idx] + NU * L * b
    pair = w * dot(b, u.conj()).real
    feedback = w * dot(force, u.conj()).real
    old = initial * np.exp(-NU * t * L)
    delta = u - old
    # At (s,t), H_(t-s) H_s u0 = H_t u0.
    inherited = w * dot(force, old.conj()).real
    fresh = np.sum(w * dot(delta, delta.conj()).real)
    cross = 2 * np.sum(w * dot(delta, old.conj()).real)
    table = []
    for end in later:
        fac = np.exp(-2 * NU * (end - t) * L)
        table.append(
            [
                np.sum(pair * fac),
                np.sum(gram * np.exp(-2 * NU * (end - t) * freq)),
                np.sum(feedback * fac),
                np.sum(inherited * fac),
            ]
        )
    return {"fresh": fresh, "cross": cross, "pairs": table}


def measure(mesh, coeff, first, idx, row, later, frozen):
    c = np.zeros((3, *mesh.l.shape), complex)
    c[:, *idx] = coeff
    u = mesh.inv(c)
    du = [mesh.inv(1j * k * c) for k in mesh.k]
    G = sum(a * x for a, x in zip(du, u))
    gh = mesh.fr(G)
    n = mesh.q(gh) - gh
    vh = n - NU * mesh.l * c
    v = mesh.inv(vh)
    gt = sum(a * x for a, x in zip(du, v))
    conv = np.zeros_like(v)
    src = np.zeros(mesh.shape)
    for i, k in enumerate(mesh.k):
        dv = mesh.inv(1j * k * vh)
        gt += dv * u[i]
        conv += dv * v[i]
        # Independent pressure Poisson source 2 tr(grad v grad u).
        for j in range(3):
            src += 2 * dv[j] * du[j][i]
    del dv
    gth = mesh.fr(gt)
    qth = mesh.q(gth)
    nt = qth - gth
    pth = mesh.fr(src) * mesh.inv_l
    dp_err = norm(mesh.inv(np.stack([1j * k * pth for k in mesh.k]) + qth))
    dp = mesh.inv(-qth)
    pressure_defect = np.sqrt(np.mean(dp_err**2) / np.mean(dot(dp, dp)))
    jh = nt - NU * mesh.l * vh
    jerk = mesh.inv(jh)
    diff = mesh.inv(NU * mesh.l * vh)
    out = heat(mesh, n, nt, c, first, idx, row["t"], later)
    del c, n, nt, vh, gth, qth, src, pth, dp_err
    g = norm(G)
    e = G / np.where(g > 0, g, 1)
    f = row["F"]
    level, fp = f["level"], f["level_prime"]
    excess = np.maximum(g - level, 0)
    log = np.log1p(excess / (level + B))
    phi = e * log
    assert abs(np.mean((g + B) * log - excess) - f["E"]) < 1e-10
    if frozen is None:
        frozen = phi
    active = g > level
    radial = active / (g + B)
    angular = log / np.where(g > 0, g, 1)
    gr = dot(e, gt)
    transverse = gt - e * gr
    A = dot(gt, phi).mean()
    qr = np.mean(radial * gr**2)
    qa = np.mean(angular * dot(transverse, transverse))
    shift = fp / (level + B)
    migration = shift * np.mean(active * gr)
    cap = shift**2 * np.mean(active * (g + B)) / 4
    out.update(
        t=row["t"],
        sha=row["sha"],
        A=A,
        A0=dot(gt, frozen).mean(),
        G0=dot(G, frozen).mean(),
        Jr=-dot(jerk, phi).mean(),
        visc=-dot(diff, phi).mean(),
        pressure=-dot(dp, phi).mean(),
        pressure_defect=pressure_defect,
        Qr=qr,
        Qa=qa,
        M=migration,
        cap=cap,
        conv2=2 * dot(conv, phi).mean(),
    )
    del transverse, gr, diff, dp, gt
    dj = sum(a * x for a, x in zip(du, jerk))
    V = np.zeros_like(v)
    for i, k in enumerate(mesh.k):
        dj += u[i] * mesh.inv(1j * k * jh)
        dg = mesh.inv(1j * k * gh)
        dr = dot(e, dg)
        col = e * (radial * dr) + angular * (dg - e * dr)
        V += col * u[i]
        V[i] += dot(col, u)
    out.update(
        JV=-dot(dj, phi).mean(),
        JV_weak=dot(jerk, V).mean(),
        A_weak=-dot(v, V).mean(),
        Gtt0=dot(dj + 2 * conv, frozen).mean(),
    )
    return out, frozen


def build(path, lane, n, checks=False):
    archive = path / (lane + ".zip")
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == PINS[lane]
    refs = REF[LANES[lane]]
    times = np.array([s["t"] for s in refs])
    name = f"{lane}-{n}.json"
    raw = json.loads((HERE.parent / name).read_text())["rows"]
    assert len(raw) == len(times)
    mesh = Mesh(tuple(n // d for d in LATTICE), LATTICE, 3)
    result, frozen = [], None
    with zipfile.ZipFile(archive) as z:
        first, k = state(z, refs[0])
        assert n > 4 * np.max(abs(k))
        idx = tuple((k[:, j] // d) % mesh.shape[j] for j, d in enumerate(LATTICE))
        for i, ref in enumerate(refs):
            if checks and i not in (3, 6, 9, 11):
                continue
            start = time.monotonic()
            coeff, keys = state(z, ref)
            row = raw[i]
            assert np.array_equal(keys, k) and row["sha"] == ref["sha"]
            assert (
                row["t"] == times[i]
                and row["Zp"] > 0
                and abs(row["Z"] - row["M"]) < 1e-9
            )
            res, frozen = measure(mesh, coeff, first, idx, row, times[i:], frozen)
            if checks:
                for key in ["A0", "G0", "Gtt0"]:
                    del res[key]
            result.append(res)
            print(
                name,
                i,
                round(time.monotonic() - start, 2),
                res["A"],
                res["JV"],
                res["Qr"],
                res["Qa"],
                res["pressure_defect"],
                flush=True,
            )
    if checks:
        name = "control-" + name
    (HERE / name).write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    build(Path(sys.argv[1]), "N320-primary", 480)
    build(Path(sys.argv[1]), "N320-primary", 432)
    for lane in ["N320-half", "N352-spatial"]:
        build(Path(sys.argv[1]), lane, 480, checks=True)
