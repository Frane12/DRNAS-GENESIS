"""Read existing snapshots only (no time evolution or interpolation)."""

import argparse
import csv
import gzip
import hashlib
import io
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from snapshots import measure

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
CASES = ("tg", "s12", "near", "tuned", "pair", "phase", "s24")
FOLDERS = ("n48d1", "n32d1", "n32d2")
# n48d1 saves every 0.1 (near every .0005, tuned every .002).
CHECK = {
    "tg": [13, 14, 46, 47, 54, 60],
    "s12": [9, 10, 39, 40, 52],
    "s24": [9, 41, 52],
    "pair": [5, 20],
    "phase": [14, 20],
    "near": [6, 7, 10, 11],
    "tuned": [10, 11, 20],
}
EXAMPLES = {
    "tg": [13, 14, 46, 47],
    "s12": [9, 39, 40],
    "near": [6, 7, 10, 11],
    "tuned": [10, 11],
    "pair": [5],
    "phase": [14],
    "s24": [41],
}
NAMES = ("E", "Z", "P", "D", "Y", "Pp", "Dp", "Yp")
SOURCES = ("E", "Z", "F", "D", "Y", "Fp", "Dp", "Yp")


def sha(bs):
    return hashlib.sha256(bs).hexdigest()


def write(path, rows):
    s = io.StringIO()
    w = csv.DictWriter(s, fieldnames=rows[0].keys(), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    b = s.getvalue().encode()
    path.write_bytes(gzip.compress(b, compresslevel=6, mtime=0) if path.suffix == ".gz" else b)


def nu(c):
    return {"near": 0.007905729, "tuned": 0.007945}.get(c, 0.004)


def snapshot_shape(n):
    k = (n - 1) // 3
    return (2 * k + 1, 2 * k + 1, k + 1, 3)


def one(task):
    path, folder, case, j, mode = task
    n = int(folder[1:3])
    raw = np.memmap(path, mode="r", dtype="<c16").reshape(-1, *snapshot_shape(n))[j]
    out, b = measure(
        raw, n, nu(case), pad=mode == "fine", shift=mode == "shift", ordered=mode == "base"
    )
    return j, mode, out, b, sha(raw.tobytes())


def ledger(root, folder, c, pool, cache):
    path = root / folder / (c + ".bin")
    n = int(folder[1:3])
    a = np.memmap(path, mode="r", dtype="<c16").reshape(-1, *snapshot_shape(n))
    history = np.genfromtxt(path.with_suffix(".csv"), names=True, delimiter=",")
    step, rem = divmod(len(history) - 1, len(a) - 1)
    assert (
        rem == 0
        and len(a) == round(history["t"][-1] / {"near": 0.0005, "tuned": 0.002}.get(c, 0.1)) + 1
    )
    tasks = [
        (path, folder, c, j, mode)
        for j in range(len(a))
        for mode in (
            ("base", "fine", "shift") if j in CHECK[c] and folder == "n48d1" else ("base",)
        )
    ]
    rows, controls, pairs = [], [], []
    prefix = folder + "_" + c
    for j, mode, res, b, dig in pool.map(one, tasks):
        src = history[j * step]
        ident = dict(run=folder, case=c, j=j, t=src["t"], nu=nu(c), sha256=dig)
        err = max(abs(res[x] - src[k]) for k, x in zip(NAMES, SOURCES))
        if err > 3.0e-10:
            raise ValueError((ident, mode, err))
        if mode != "base":
            controls.append(dict(**ident, method=mode, **res))
            continue
        rows.append(dict(**ident, **res, err_history=err))
        if folder == "n48d1" and j in EXAMPLES[c]:
            (ROOT / "fields" / f"{prefix}_{j:03}.gz").write_bytes(
                gzip.compress(a[j].tobytes(), mtime=0)
            )
        for r, p, q in np.ndindex(b.shape[:3]):
            e, f, d, dfr, dfp, dfq = b[r, p, q]
            pairs.append(
                dict(
                    run=folder,
                    case=c,
                    j=j,
                    t=src["t"],
                    r=r,
                    p=p,
                    q=q,
                    Etransfer=e,
                    F=f,
                    Dp_nonlinear=d,
                    Fp_r=dfr,
                    Fp_p=dfp,
                    Fp_q=dfq,
                )
            )
    write(cache / (prefix + "_fields.csv"), rows)
    if controls:
        write(cache / (prefix + "_quad.csv"), controls)
    write(cache / (prefix + "_pairs.csv.gz"), pairs)
    print(
        prefix,
        len(rows),
        len(controls),
        len(pairs),
        max(x["err_history"] for x in rows),
        flush=True,
    )


def merge(cache):
    for suffix, target in [
        ("_fields.csv", "fields.csv"),
        ("_quad.csv", "quadrature.csv"),
        ("_pairs.csv.gz", "ordered.csv.gz"),
    ]:
        rows = []
        for path in sorted(cache.glob("*" + suffix)):
            raw = path.read_bytes()
            if path.suffix == ".gz":
                raw = gzip.decompress(raw)
            rows.extend(csv.DictReader(io.StringIO(raw.decode())))
        write(DATA / target, rows)


def verify_examples():
    rows = list(csv.DictReader(open(DATA / "fields.csv")))
    with gzip.open(DATA / "ordered.csv.gz", "rt") as f:
        triads = {}
        for r in csv.DictReader(f):
            if r["run"] == "n48d1":
                triads.setdefault((r["case"], int(r["j"])), []).append(r)
    count = 0
    for row in rows:
        c, j = row["case"], int(row["j"])
        if row["run"] != "n48d1" or j not in EXAMPLES[c]:
            continue
        bs = gzip.decompress((ROOT / "fields" / f"n48d1_{c}_{j:03}.gz").read_bytes())
        assert sha(bs) == row["sha256"]
        measured, b = measure(
            np.frombuffer(bs, dtype="<c16").reshape(snapshot_shape(48)), 48, nu(c)
        )
        for k, v in measured.items():
            np.testing.assert_allclose(float(row[k]), v, rtol=3e-10, atol=2e-10)
        values = np.array(
            [
                [float(a[k]) for k in ("Etransfer", "F", "Dp_nonlinear", "Fp_r", "Fp_p", "Fp_q")]
                for a in triads[c, j]
            ]
        )
        np.testing.assert_allclose(b.reshape(-1, 6), values, rtol=3e-10, atol=2e-10)
        count += 1
    assert count == sum(map(len, EXAMPLES.values()))
    print("Archived fields and ordered transfers checked", count)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--all", type=Path, help="directory of pre-existing binary fields with original CSVs"
    )
    p.add_argument("--cache", type=Path)
    p.add_argument("--jobs", type=int, default=3)
    args = p.parse_args()
    if args.all:
        assert args.cache
        args.cache.mkdir(exist_ok=True, parents=True)
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for c in CASES:
                for folder in FOLDERS:
                    ledger(args.all, folder, c, pool, args.cache)
        merge(args.cache)
    else:
        verify_examples()
