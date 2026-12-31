"""Independent rotational-form check of both tangents. No stepping or restart."""

import argparse
import gzip
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import fft

from fields import DATA, EXAMPLES, ROOT, sha, snapshot_shape, write
from histories import read, rows
from snapshots import avg, axes, dot, expand, ft, grid


def cross(a, b):
    return np.stack(
        [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    )


def tangent(raw, n, vis):
    K = (n - 1) // 3
    m = fft.next_fast_len(4 * K + 2, real=True)
    k, L, keep = grid(K, m)

    def inv(v):
        return fft.irfftn(v, axes=axes, s=(m,) * 3, norm="forward")

    U = expand(raw, m, False)
    u = inv(U)
    w = inv(1j * cross(k, U))
    Lu = inv(L * U)
    a = ft(cross(u, w))
    # True Bernoulli projection, rest pressure recovered from the same field.
    H = -1j * dot(k, a) / np.where(L == 0, 1, L)
    p = H - ft(0.5 * dot(u, u))
    p[0, 0, 0] = 0
    N = a - np.stack([1j * kj * H for kj in k])
    N[:, 0, 0, 0] = 0
    D = vis * avg(Lu, Lu)
    F = avg(Lu, inv(N))
    tail = N * (~keep)

    def part(h):
        return (
            avg(inv(L * h), inv(N)),
            avg(Lu, cross(inv(h), w)),
            avg(Lu, cross(u, inv(1j * cross(k, h)))),
        )

    f = N - vis * L * U
    dp = 2 * vis * avg(Lu, inv(L * f))
    fp = sum(part(f))
    fpK = sum(part(keep * f))
    receiver, first, second = part(tail)
    delta = fp - fpK
    assert abs(delta - receiver - first - second) < 2.0e-11 and receiver >= -1.0e-12
    return dict(
        F=F,
        D=D,
        Y=F - D,
        Dp=dp,
        Fp_K=fpK,
        Fp_NS=fp,
        Yp_K=fpK - dp,
        Yp_NS=fp - dp,
        Lp_K=(fpK - F / D * dp) / D,
        Lp_NS=(fp - F / D * dp) / D,
        tail_receiver=receiver,
        tail_velocity=first,
        tail_vorticity=second,
        p_rms=np.sqrt(np.mean(inv(p) ** 2)),
    )


def job(task):
    folder, meta, j, t = task
    run, c = meta["run"], meta["case"]
    n = int(run[1:3])
    if folder:
        a = np.memmap(folder / run / (c + ".bin"), dtype="<c16", mode="r").reshape(
            -1, *snapshot_shape(n)
        )
        raw = a[j]
    else:
        raw = np.frombuffer(
            gzip.decompress((ROOT / "fields" / f"{run}_{c}_{j:03}.gz").read_bytes()), dtype="<c16"
        ).reshape(snapshot_shape(n))
    out = tangent(raw, n, float(meta["nu"]))
    return dict(run=run, case=c, j=j, t=t, sha256=sha(raw.tobytes()), **out)


def run(folder, jobs):
    samples = {(r["run"], r["case"], int(r["j"])): r for r in rows("fields.csv")}
    tasks = []
    src = {}
    for s in rows("sources.csv"):
        r, c = s["run"], s["case"]
        if s["geometry"] != "True":
            continue
        a = read(s)
        n = int(r[1:3])
        count = int(s["bytes"]) // (16 * np.prod(snapshot_shape(n)))
        period = (len(a) - 1) // (count - 1)
        if folder:
            assert sha((folder / r / (c + ".bin")).read_bytes()) == s["bin_sha256"]
        for j in range(count):
            if not folder and (r != "n48d1" or j not in EXAMPLES[c]):
                continue
            t = a[j * period]["t"]
            src[r, c, j] = a[j * period]
            tasks.append((folder, s, j, t))
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        result = list(pool.map(job, tasks))
    maxerr = 0.0
    for q in result:
        idx = q["run"], q["case"], q["j"]
        a = src[idx]
        assert q["sha256"] == samples[idx]["sha256"]
        e = [
            abs(q[k] - a[m]) for k, m in [("Dp", "Dp"), ("Fp_K", "Pp"), ("Yp_K", "Yp"), ("Y", "Y")]
        ]
        x = samples[idx]
        e.extend(
            (
                abs(q["p_rms"] - float(x["p_rms"])),
                abs(
                    q["Yp_NS"]
                    - (float(x["Yp"]) - float(x["Fp_cut_omega"]) - float(x["Fp_cut_strain"]))
                ),
            )
        )
        q["error"] = max(e)
        assert q["error"] < 2.0e-10
        maxerr = max(q["error"], maxerr)
    if folder:
        write(DATA / "tangents.csv", result)
    else:
        ref = {(r["case"], int(r["j"])): r for r in rows("tangents.csv") if r["run"] == "n48d1"}
        for q in result:
            for k, v in q.items():
                if k not in ("sha256", "case", "run"):
                    np.testing.assert_allclose(
                        float(ref[q["case"], q["j"]][k]), v, rtol=1.0e-9, atol=2.0e-10
                    )
    print("Independent full/retained tangents", len(result), "max abs residual", maxerr)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--all", type=Path)
    p.add_argument("--jobs", type=int, default=3)
    args = p.parse_args()
    run(args.all, args.jobs)
