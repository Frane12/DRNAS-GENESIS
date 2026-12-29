"""Instantaneous untruncated periodic NS vector field on face-aligned interpolants."""

import csv
import sys
from pathlib import Path

import numpy as np
from scipy import fft

from prepare import KEYS, NU, N


def dot(x, y):
    return np.einsum("i...,i...->...", x, y)


def evaluate(u0, K, n):
    # Positive x,y,z faces. After transpose, components and coordinate order agree.
    a = fft.rfftn(u0.transpose(0, 3, 2, 1), axes=(1, 2, 3), norm="forward")
    r = np.arange(-K, K + 1)
    ids = np.ix_(r, r, np.arange(K + 1))
    c = np.zeros((3, n, n, n // 2 + 1), complex)
    c[:, *ids] = a[:, *ids]
    freq = np.rint(fft.fftfreq(n) * n)
    k = np.meshgrid(freq, freq, np.arange(n // 2 + 1), indexing="ij", sparse=True)
    l = sum(x * x for x in k)
    factor = np.divide(1.0, l, out=np.zeros_like(l), where=l > 0)
    weights = np.full(n // 2 + 1, 2.0)
    weights[0] = 1
    if n % 2 == 0:
        weights[-1] = 1
    assert n > 6 * K

    def inner(x, y, op=1):
        return np.sum(weights * op * dot(x.conj(), y).real)

    def longitudinal(x):
        div = sum(b * y for b, y in zip(k, x)) * factor
        return np.stack([b * div for b in k])

    def inv(x):
        return fft.irfftn(x, axes=(1, 2, 3), s=(n, n, n), norm="forward", workers=1)

    def fw(x):
        return fft.rfftn(x, axes=(1, 2, 3), norm="forward", workers=1)

    for i, b in enumerate(k):
        c[i] *= np.exp(-1j * np.pi * b / N)
    c -= longitudinal(c)
    u = inv(c)
    du = [inv(1j * b * c) for b in k]
    G = sum(y * x for y, x in zip(u, du))
    gh = fw(G)
    qh = longitudinal(gh)
    nn = qh - gh
    vh = nn - NU * l * c
    v = inv(vh)
    lu = inv(l * c)
    # Adjoint for the fixed unprojected advective extension DG[h].
    adj = np.zeros_like(u)
    gt = sum(y * x for y, x in zip(v, du))
    strain = 0.0
    for i, b in enumerate(k):
        gt += u[i] * inv(1j * b * vh)
        adj += u[i] * inv(1j * b * l * c)
        adj[i] -= dot(du[i], lu)
        strain -= np.mean(v[i] * dot(v, du[i]))
    del u, du, v
    th = fw(gt)
    nt = longitudinal(th) - th
    jh = nt - NU * l * vh
    luJ = inner(c, jh, l)
    grad = inner(vh, vh, l)
    vJ = inner(vh, jh)
    ca = -np.mean(dot(G, adj))
    cp = np.mean(dot(inv(qh), adj))
    cv = -NU * np.mean(dot(lu, adj))
    visc = -NU * inner(c, vh, l * l)
    pressure_t = -inner(c, th + nt, l)
    np.testing.assert_allclose(
        [luJ, vJ], [ca + cp + cv + visc, strain - NU * grad], rtol=1e-8, atol=2e-12
    )
    return {
        "K": K,
        "n": n,
        "U": inner(c, c),
        "Z": inner(c, c, l),
        "Y": inner(c, vh, l),
        "Ydot": luJ + grad,
        "grad_v2": grad,
        "LuJ": luJ,
        "LuJ_adv": ca,
        "LuJ_pressure": cp,
        "LuJ_visc_donor": cv,
        "LuJ_visc": visc,
        "Lu_gradPt": pressure_t,
        "J2": inner(jh, jh),
        "v2": inner(vh, vh),
        "vJ": vJ,
        "strain": strain,
        "gradPt2": inner(th + nt, th + nt),
        "heat_gram": inner(nn, nn, l * l),
        "heat_feedback": inner(c, nt + NU * l * nn, l * l),
    }


def sample(d, k):
    if k in KEYS:
        p = d / ("state.bin" if k == KEYS[-1] else f"field_{k}.bin")
        return np.fromfile(p, "<f4").astype(float).reshape(3, N, N, N), "archive"
    return np.fromfile(d / "main" / f"{k}.raw", float).reshape(3, N, N, N), "replay"


if __name__ == "__main__":
    d = Path(sys.argv[1])
    times = np.loadtxt(d / "times.txt")[:, 1]
    with (d / "tangent.csv").open("w") as f:
        writer = None
        for k in [1, 7, 11, 21, 5579, 42, 71, 123, 284, 800]:
            u, source = sample(d, k)
            for K, n in (
                [(20, 125), (16, 100), (24, 147)]
                if k in (21, 71, 5579)
                else [(20, 125)]
            ):
                item = dict(k=k, t=times[k], source=source, **evaluate(u, K, n))
                if writer is None:
                    writer = csv.DictWriter(f, fieldnames=item, lineterminator="\n")
                    writer.writeheader()
                writer.writerow(item)
                print(k, K, item["LuJ"], item["Ydot"], flush=True)
                f.flush()
