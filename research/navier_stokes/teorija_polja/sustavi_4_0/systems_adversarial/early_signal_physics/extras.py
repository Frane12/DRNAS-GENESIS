"""Archived controls outside the seven dense series and extra quadrature around returns."""

import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from fields import DATA, sha, snapshot_shape, write
from geometry import test
from histories import read, rows
from snapshots import measure

# Also inspect the sign changes of the transverse contribution at small magnitude.
EXTRA = {
    "s12": [6, 7, 8, 30, 31],
    "tg": [15, 49, 50],
    "phase": [3, 4, 5],
    "tuned": [5, 6],
    "s24": [21, 22],
}


def job(task):
    path, s, j, t, mode = task
    n = int(s["run"][1:3])
    a = np.memmap(path, mode="r", dtype="<c16").reshape(-1, *snapshot_shape(n))
    v = float(s["nu"])
    data = dict(run=s["run"], case=s["case"], j=j, t=t, nu=v, sha256=sha(a[j].tobytes()))
    if mode == "extra":
        g = test(a[j], n, v)
        x, _ = measure(a[j], n, v, ordered=False)
        return dict(**data, **g, **x)
    x, _ = measure(a[j], n, v, shift=mode == "shift", pad=mode == "fine", ordered=False)
    return dict(**data, method=mode, **x)


def run(folder):
    tasks = []
    sources = {}
    for s in rows("sources.csv"):
        r, c = s["run"], s["case"]
        if "dt01" in r:
            continue
        path = folder / r / (c + ".bin")
        assert sha(path.read_bytes()) == s["bin_sha256"]
        n = int(r[1:3])
        count = int(s["bytes"]) // (16 * np.prod(snapshot_shape(n)))
        a = read(s)
        step = (len(a) - 1) // (count - 1)
        if s["geometry"] != "True":
            indices = [0, count // 2, count - 1]
            modes = ["extra"]
        elif r == "n48d1" and c in EXTRA:
            indices = EXTRA[c]
            modes = ["fine", "shift"]
        else:
            continue
        for j in indices:
            sources[r, c, j] = a[j * step]
            for mode in modes:
                tasks.append((path, s, j, a["t"][j * step], mode))
    with ProcessPoolExecutor(max_workers=3) as pool:
        result = list(pool.map(job, tasks))
    tests, ctrl = [], []
    for x in result:
        a = sources[x["run"], x["case"], x["j"]]
        for name, tag in [
            ("Yp", "Yp"),
            ("F", "P"),
            ("D", "D"),
            ("Y", "Y"),
            ("Dp", "Dp"),
            ("Fp", "Pp"),
        ]:
            assert abs(a[tag] - x[name]) < 2e-10
        if "method" in x:
            ctrl.append(x)
        else:
            assert abs(x["Hp"] - x["Fp_pressure"]) < 1e-10
            tests.append(x)
    write(DATA / "other_fields.csv", tests)
    write(DATA / "other_quadrature.csv", ctrl)
    print("Additional snapshots and quadratures", len(tests), len(ctrl))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
