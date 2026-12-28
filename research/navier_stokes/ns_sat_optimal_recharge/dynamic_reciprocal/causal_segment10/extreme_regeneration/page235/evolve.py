"""Generate compact Fourier states for both step sizes, with an H2 tail stop."""

import ctypes as ct
import json
import sys
import time
from pathlib import Path

import numpy as np

from experiment import NU, Cube


class Engine:
    def __init__(self, n, lib):
        self.lib = ct.CDLL(str(Path(lib).resolve()))
        self.lib.create_grid.argtypes = [ct.c_int]
        self.lib.create_grid.restype = ct.c_void_p
        self.lib.advance.argtypes = [ct.c_void_p, ct.c_void_p, ct.c_double, ct.c_double]
        self.lib.advance.restype = None
        self.lib.release_grid.argtypes = [ct.c_void_p]
        self.lib.release_grid.restype = None
        self.obj = self.lib.create_grid(n)
        self.n = n
        self.K = K = (n - 1) // 3
        self.ix = np.arange(-K, K + 1)
        i, j, k = np.meshgrid(
            self.ix, self.ix, np.arange(K + 1), indexing="ij", sparse=True
        )
        self.l = i * i + j * j + k * k
        self.w = np.where(k == 0, 1.0, 2.0)
        self.edge = np.maximum(np.maximum(abs(i), abs(j)), k) >= 0.8 * K

    def close(self):
        self.lib.release_grid(self.obj)
        self.obj = None

    def extract(self, u):
        return np.ascontiguousarray(
            u[:, self.ix[:, None], self.ix[None, :], : self.K + 1]
        )

    def step(self, a, h):
        assert self.obj and a.flags.c_contiguous and a.dtype == np.complex128
        assert a.shape == (3, *self.l.shape)
        self.lib.advance(self.obj, a.ctypes.data, h, NU)

    def state(self, a):
        mass = self.w * np.sum(abs(a) ** 2, axis=0)
        z = mass * self.l
        pal = z * self.l
        return (
            float(mass.sum()),
            float(z.sum()),
            float(pal[self.edge].sum() / pal.sum()),
        )


def evolve(n, half, folder, lib):
    start = time.monotonic()
    g = Engine(n, lib)
    v = g.extract(Cube(n).initial(35))
    folder.mkdir(exist_ok=True, parents=True)
    tag = f"n{n}_h{half}"
    records = []
    # Units of 1/800. Endpoints of every subinterval are shared exactly.
    tick = 0
    while True:
        U, Z, tail = g.state(v)
        accepted = np.isfinite(tail) and tail <= 1.0e-4
        save = bool(
            accepted
            and (
                tick <= 16
                and not tick % 2
                or tick <= 80
                and not tick % 16
                or not tick % 40
            )
        )
        records.append({"t": tick / 800, "U": U, "Z": Z, "tail": tail, "save": save})
        if save:
            np.save(folder / f"{tag}_{tick}.npy", v)
        if not accepted or tick >= 4000:
            break
        step = (2 if tick < 16 else 8 if tick < 80 else 16) // (1 + half)
        # From .1 onward sample both runs on the .05 mesh. Split a coarse
        # step where needed, and bisect that same schedule on the half lane.
        if tick >= 80:
            step = (8 if tick % 40 >= 32 else 16) // (1 + half)
        g.step(v, step / 800)
        tick += step
    g.close()
    Path(tag + "_history.json").write_text(
        json.dumps(records, indent=1, allow_nan=False) + "\n"
    )
    print(tag, len(records), records[-1], time.monotonic() - start, flush=True)


if __name__ == "__main__":
    base = Path(sys.argv[1])
    half = int(sys.argv[2])
    for n in (48, 64, 96, 128):
        evolve(n, half, base, base / "advance.so")
