"""Compare two verified MAC18 exports, including grid phase and cutoff effects."""
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile

import numpy as np


class Run:
    def __init__(self, path):
        self.path = Path(path)
        with zipfile.ZipFile(path) as a:
            def table(name):
                return list(csv.DictReader(io.TextIOWrapper(a.open(name + ".csv"))))

            self.history = table("history")
            row = self.history[0]
            self.n = int(row["N"])
            self.scene = int(row["scene"])
            self.nu = dict(r.split("=", 1) for r in a.read("lab/transit.txt").decode()
                           .splitlines() if "=" in r)["nu_fp32"]
            self.cross = table("lab/crossings")
            self.fields = {(int(s["level"]), s["role"]): s for s in table("lab/record_fields")}

    def velocity(self, level, role):
        s = self.fields[level, role]
        with zipfile.ZipFile(self.path) as a:
            data = a.read("lab/" + s["file"])
        assert hashlib.sha256(data).hexdigest() == s["sha256"]
        return np.frombuffer(data, "<f4", count=3*self.n**3).reshape((3,) + (self.n,)*3).astype(float)

    def spectrum(self, level, align, cut):
        if level == 0:
            t = 0.
            u = self.velocity(0, "initial")
        else:
            c = self.cross[level-1]
            t = float(c["t_hi"])
            u = self.velocity(level, "hit")
            if align:
                t0, ta = float(c["t_lo"]), float(c["t_linear"])
                alpha = (ta - t0) / (t - t0)
                assert 0 <= alpha <= 1
                u = alpha * u + (1 - alpha) * self.velocity(level, "left")
                t = ta
        n = self.n
        V = np.fft.fftn(u, axes=(-3, -2, -1), norm="forward")
        g = np.rint(np.fft.fftfreq(n) * n)
        z, y, x = np.meshgrid(g, g, g, indexing="ij", sparse=True)
        for i, d in enumerate((x, y, z)):
            # i-component lives at a cell centre + h/2 in direction i.
            V[i] *= np.exp(-1j*np.pi/n * (x+y+z+d))
        power = np.sum(abs(V)**2, axis=0)
        np.testing.assert_allclose(power.sum(), (u*u).sum()/n**3, rtol=1e-11)
        h2 = power * (1+x*x+y*y+z*z)**2
        tail = np.sqrt(h2[(abs(x)>cut)|(abs(y)>cut)|(abs(z)>cut)].sum() / h2.sum())
        k = np.arange(-cut, cut+1) % n
        return t, V[(slice(None),) + np.ix_(k, k, k)], tail


def compare(first, second):
    a, b = Run(first), Run(second)
    assert a.scene == b.scene and a.nu == b.nu
    cut = min(a.n, b.n)//2 - 1
    k = np.arange(-cut, cut+1)
    z, y, x = np.meshgrid(k, k, k, indexing="ij", sparse=True)
    weight = (1 + x*x + y*y + z*z)**2

    def sample(level, align):
        t1, A, tail1 = a.spectrum(level, align, cut)
        t2, B, tail2 = b.spectrum(level, align, cut)
        diff = abs(A - B)**2
        norm = abs(B)**2
        l2 = np.sqrt(diff.sum() / norm.sum())
        h2 = np.sqrt((weight * diff).sum() / (weight * norm).sum())
        if level == 0:
            assert l2 < 1e-5, "check initial fields and face offsets"
        return dict(level=level, sampling="linear" if align else "accepted",
                    times=[t1,t2], common_L2=l2, common_H2=h2, relative_H2_tail=[tail1,tail2])

    rows = [sample(0, False)]
    for level in range(1, min(len(a.cross), len(b.cross)) + 1):
        for align in (False, True):
            rows.append(sample(level, align))
    return dict(files=[a.path.name,b.path.name], cut=cut, measurements=rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(json.dumps(compare(*sys.argv[1:]), indent=2, allow_nan=False))
