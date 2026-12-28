"""FFTW backend, used for the refined pass and the large padded diagnostics."""

import csv
import ctypes as ct
import json
import sys
import time
from pathlib import Path

import numpy as np

from evolve import Engine
from experiment import FACTORS, NU, Cube, totals


def native(g, m):
    g.lib.create_sampler.argtypes = [ct.c_int]
    g.lib.create_sampler.restype = ct.c_void_p
    g.lib.measure.argtypes = [
        ct.c_void_p,
        ct.c_void_p,
        ct.c_int,
        ct.c_double,
        ct.c_void_p,
        ct.c_void_p,
    ]
    g.lib.measure.restype = None
    g.lib.release_sampler.argtypes = [ct.c_void_p]
    g.lib.release_sampler.restype = None
    g.sampler = g.lib.create_sampler(m)
    g.m = m
    assert m > 4 * g.K and m % 2 == 0


def evaluate(g, v, t, refs):
    assert (
        v.shape == (3, *g.l.shape) and v.dtype == np.complex128 and v.flags.c_contiguous
    )
    assert refs.shape == (3,) and refs.dtype == np.float64 and refs.flags.c_contiguous
    data = np.empty(44)
    g.lib.measure(g.sampler, v.ctypes.data, g.K, NU, refs.ctypes.data, data.ctypes.data)
    raw = dict(
        zip(
            ["Z", "U", "Phi", "rad", "ang", "Jrate", "flux", "div", "vmax"],
            data[:9],
            strict=True,
        )
    )
    a = data[9:].reshape(5, 7)
    keys = ["rate", "low", "mid", "abs_mid", "young", "signed_cost", "split_error"]
    split = {
        str(c): dict(zip(keys, x, strict=True)) for c, x in zip(FACTORS, a, strict=True)
    }
    return dict(t=t, b=refs[0], **raw, split=split)


def states(base, n, m, half):
    g = Engine(n, base / "sample.so")
    native(g, m)
    tag = f"n{n}_h{half}"
    history = json.loads(Path(tag + "_history.json").read_text())
    out = Path(tag + f"_m{m}.json")
    refs = np.zeros(3)
    rows = []
    for h in history:
        if not h["save"]:
            continue
        start = time.monotonic()
        v = np.load(base / f"{tag}_{round(800 * h['t'])}.npy")
        r = evaluate(g, v, h["t"], refs)
        assert abs(r["Z"] - h["Z"]) < 1.0e-9 and abs(r["U"] - h["U"]) < 1.0e-9
        rows.append(r)
        out.write_text(json.dumps(rows, indent=1, allow_nan=False) + "\n")
        print(tag, m, h["t"], time.monotonic() - start, flush=True)
    g.lib.release_sampler(g.sampler)
    g.close()


def series(g, cube, seed, steps=8, dt=0.0025, stride=2):
    v = g.extract(cube.initial(seed))
    refs = np.zeros(3)
    rows = []
    worst = 0.0
    for i in range(steps + 1):
        U, Z, tail = g.state(v)
        worst = max(worst, tail)
        if i % stride == 0:
            row = evaluate(g, v, i * dt, refs)
            assert abs(row["Z"] - Z) < 1.0e-9 and abs(row["U"] - U) < 1.0e-9
            rows.append(row)
        if i < steps:
            g.step(v, dt)
    return rows, worst


def screen(base):
    g = Engine(24, base / "sample.so")
    native(g, 32)
    cube = Cube(24)
    with open("refined.csv", "w") as f:
        for i in range(1, 1001):
            rows, tail = series(g, cube, i)
            batch = [dict(seed=i, c=c, tail=tail, **totals(rows, c)) for c in FACTORS]
            if i == 1:
                writer = csv.DictWriter(
                    f, fieldnames=batch[0].keys(), lineterminator="\n"
                )
                writer.writeheader()
            writer.writerows(batch)
            if i % 10 == 0:
                f.flush()
    g.lib.release_sampler(g.sampler)
    g.close()


if __name__ == "__main__":
    base = Path(sys.argv[1])
    if sys.argv[2] == "screen":
        screen(base)
    else:
        states(base, *map(int, sys.argv[2:]))
