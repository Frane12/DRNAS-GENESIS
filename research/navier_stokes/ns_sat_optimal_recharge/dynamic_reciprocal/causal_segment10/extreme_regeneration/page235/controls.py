"""Conservative full-complex cross-check and a fixed Fourier state quadrature audit."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy import fft

from evolve import Engine
from experiment import NU, Cube, Mesh, totals
from fast import evaluate, native
from measure import expand


def shifted(v, m, phase):
    out = expand(v, m)
    k = np.rint(fft.fftfreq(m, 1 / m))
    h = np.rint(fft.rfftfreq(m, 1 / m))
    dot = phase[0] * k[:, None, None] + phase[1] * k[None, :, None] + phase[2] * h
    return out * np.exp((2j * np.pi / m) * dot)


def conservative(n, seed, steps, dt):
    # Independent Hermitian completion, full complex FFT and div(u tensor u).
    cube = Cube(n)
    u = fft.fftn(cube.inv(cube.initial(seed)), axes=(1, 2, 3), norm="forward")
    f = np.rint(fft.fftfreq(n, 1 / n))
    k = np.array(np.meshgrid(f, f, f, indexing="ij"))
    l = (k * k).sum(0)
    mask = np.max(abs(k), axis=0) <= cube.cut
    u *= mask

    def rhs(a):
        v = fft.ifftn(a, axes=(1, 2, 3), norm="forward").real
        stress = fft.fftn(v[:, None] * v[None, :], axes=(-3, -2, -1), norm="forward")
        G = 1j * np.einsum("ij...,j...->i...", stress, k)
        Q = k * (k * G).sum(0) / np.maximum(l, 1)
        return mask * (Q - G) - NU * l * a

    for i in range(steps + 1):
        yield u[..., : n // 2 + 1]
        if i == steps:
            break
        a = rhs(u)
        b = rhs(u + dt * a / 2)
        c = rhs(u + dt * b / 2)
        u += (dt / 6) * (a + 2 * b + 2 * c + rhs(u + dt * c))


def check(base):
    n = 36
    dt = 0.00125
    g = Engine(n, base / "sample.so")
    native(g, 96)
    cube = Cube(n)
    v = g.extract(cube.initial(35))
    refs = np.zeros(3)
    with (base / "verified/36_0.00125_2_0.02_35_96_0.001.csv").open() as f:
        prior = list(csv.DictReader(f))
    field = scalar = price = 0.0
    rows = []
    for i, u in enumerate(conservative(n, 35, 16, dt)):
        if i:
            g.step(v, dt)
        alt = g.extract(u)
        field = max(
            field, float(np.linalg.norm((v - alt).ravel()) / np.linalg.norm(v.ravel()))
        )
        if i % 2:
            continue
        row = evaluate(g, alt, dt * i, refs)
        rows.append(row)
        p = prior[i // 2]
        for k, key in [
            ("t", "t"),
            ("Z", "Z"),
            ("U", "U"),
            ("b", "b"),
            ("rad", "rad"),
            ("ang", "ang"),
            ("flux", "work"),
            ("Phi", "phi"),
            ("Jrate", "Jdot"),
        ]:
            scalar = max(scalar, abs(row[k] - float(p[key])))
        for c in ("0.5", "1.0", "2.0"):
            a = row["split"][c]
            rem = row["flux"] - a["low"] - 0.75 * row["ang"]
            scalar = max(
                scalar,
                abs(rem - float(p[c + "_rem"])),
                abs(a["low"] - float(p[c + "_low"])),
            )
            price = max(price, abs(a["young"] / float(p[c + "_cost"]) - 1))
    assert field < 1.0e-12 and scalar < 1.0e-10 and price < 1.0e-10
    g.lib.release_sampler(g.sampler)
    g.close()
    print("independent errors", field, scalar, price, flush=True)
    Path("conservative.json").write_text(
        json.dumps(
            {
                "field_relative": field,
                "scalar_abs": scalar,
                "price_relative": price,
                "rows": rows,
            },
            indent=1,
            allow_nan=False,
        )
        + "\n"
    )


def quadrature(base):
    # Hold the trajectory fixed and change only diagnostic M and the lattice origin.
    m = 96
    mesh = Mesh((m,) * 3)
    refs = None
    rows = []
    for tick in range(0, 17, 2):
        v = np.load(base / f"n48_h1_{tick}.npy")
        refs, raw, split = mesh.evaluate(shifted(v, m, (0.31, 0.53, 0.73)), NU, refs)
        rows.append(dict(t=tick / 800, b=refs[0], **raw, split=split))
    Path("shifted.json").write_text(json.dumps(rows, indent=1, allow_nan=False) + "\n")
    print("shifted", totals(rows, 1.0), flush=True)


if __name__ == "__main__":
    base = Path(sys.argv[1])
    check(base)
    quadrature(base)
