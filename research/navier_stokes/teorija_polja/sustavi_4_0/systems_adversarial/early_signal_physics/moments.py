"""Band-by-band viscous part read directly from the saved primitive coefficients."""

import sys
from pathlib import Path

import numpy as np

from fields import DATA, sha, snapshot_shape, write
from histories import rows


def moments(raw, n, vis):
    K = (n - 1) // 3
    z, y, x = np.ogrid[-K : K + 1, -K : K + 1, : K + 1]
    L = x * x + y * y + z * z
    bid = np.searchsorted([4, 16, 64, 256, 1024, 4096], L, side="right")
    speed = (np.abs(raw) ** 2).sum(axis=-1) * np.where(x == 0, 1.0, 2.0)
    for i in range(7):
        a, b = L[bid == i], speed[bid == i]
        yield dict(
            r=i,
            E=np.sum(b) / 2,
            Z=np.sum(a * b) / 2,
            D=vis * np.sum(a * a * b),
            Dp_diffusion=-2 * vis**2 * np.sum(a**3 * b),
        )


def run(folder):
    files = {}
    result = []
    checks = {(r["run"], r["case"]): r for r in rows("sources.csv")}
    for r in rows("fields.csv"):
        run, c, j = r["run"], r["case"], int(r["j"])
        n = int(run[1:3])
        if (run, c) not in files:
            path = folder / run / (c + ".bin")
            assert sha(path.read_bytes()) == checks[run, c]["bin_sha256"]
            files[run, c] = np.memmap(path, mode="r", dtype="<c16").reshape(-1, *snapshot_shape(n))
        raw = files[run, c][j]
        assert sha(raw.tobytes()) == r["sha256"]
        for values in moments(raw, n, float(r["nu"])):
            result.append(dict(run=run, case=c, j=j, t=r["t"], **values))
    write(DATA / "moments.csv", result)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
