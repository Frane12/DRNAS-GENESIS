"""Geometry response on the identical stored states. Instantaneous RHS only.
Cross-check the pressure reconstructed from tr(A^2) against the projection form.
"""

import argparse
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import fft

from fields import DATA, EXAMPLES, ROOT, sha, snapshot_shape, write
from histories import rows
from snapshots import avg, axes, curl, expand, ft, grad, grid, mul, sym


def product(a, b):
    return np.einsum("ij...,jk...->ik...", a, b)


def pair(a, b):
    return np.einsum("ij...,ij...->...", a, b).mean()


def test(raw, n, vis):
    # Independent quadrature with 4K+2 nodes and a different form for the source.
    K = (n - 1) // 3
    m = 4 * K + 2
    k, L, keep = grid(K, m)

    def inv(v):
        return fft.irfftn(v, axes=axes, s=(m,) * 3, norm="forward")

    u = expand(raw, m, False)
    Ah = grad(k, u)
    A = inv(Ah)
    S = sym(A)
    O = A - S
    wh = curl(Ah)
    w = inv(wh)
    Bh = grad(k, wh)
    B = inv(Bh)
    C = product(B, B.swapaxes(0, 1)) - product(B.swapaxes(0, 1), B)
    J = np.stack([mul(sym(inv(1j * kj * Ah)), w) for kj in k], axis=1)
    Q = product(S, B) - product(B, S)
    # S:C_B[V] = 2(S B - B S):V, using symmetry of S.
    q = np.einsum("ij...,ji...->...", A, A)
    ph = ft(q) / np.where(L == 0, 1, L)
    ph[0, 0, 0] = 0
    H = np.array([[inv(-ki * kj * ph) for kj in k] for ki in k])
    R = dict(
        pad=m,
        G=pair(S, C),
        K_S=-pair(product(S, S), C) + 2 * pair(Q, Q),
        K_rotation=-pair(product(O, O), C) - 2 * pair(Q, product(B, O)),
        K_H=-pair(H, C),
        K_J=2 * pair(Q, J),
        K_nu=-vis * (pair(inv(Ah * L), C) + 2 * pair(Q, inv(Bh * L))),
        Hp=-avg(w, mul(H, w)),
        trace_rms=np.sqrt(np.mean((np.trace(H) + q) ** 2)),
        T1=pair(B, J),
    )
    del J, H, O
    ah = ft(mul(A, inv(u)))
    f = -ah - np.array([1j * kj * ph for kj in k]) - vis * L * u

    def derivative(h):
        D = grad(k, h)
        return pair(inv(D), C) + 2 * pair(Q, inv(grad(k, curl(D))))

    R["Gp_full"] = sum(R[k] for k in ("K_S", "K_rotation", "K_H", "K_J", "K_nu"))
    R["Gp_K"] = derivative(f * keep)
    R["cut"] = derivative(-f * (~keep))
    R["error_full"] = R["Gp_full"] - derivative(f)
    R["error_K"] = R["Gp_full"] + R["cut"] - R["Gp_K"]
    # M' and D'' are checked with the independent projected second tangent.
    fk = f * keep
    wk = curl(grad(k, fk))
    R["Mp"] = 2 * avg(inv(L * wh), inv(L * wk))
    R["Dpp"] = 2 * vis * (R["Gp_K"] - vis * R["Mp"])
    df = -ft(mul(A, inv(fk)) + mul(inv(grad(k, fk)), inv(u))) - vis * L * fk
    # Pressure derivative is orthogonal to the solenoidal Fourier receiver.
    Lf = inv(L * fk)
    R["error_Dpp"] = R["Dpp"] - 2 * vis * (avg(Lf, Lf) + avg(inv(L * u), inv(L * keep * df)))
    return R


def job(task):
    src, row = task
    run, c, j = row["run"], row["case"], int(row["j"])
    n = int(run[1:3])
    if src:
        path = src / run / (c + ".bin")
        raw = np.memmap(path, mode="r", dtype="<c16").reshape(-1, *snapshot_shape(n))[j]
    else:
        bs = gzip.decompress((ROOT / "fields" / f"{run}_{c}_{j:03}.gz").read_bytes())
        raw = np.frombuffer(bs, dtype="<c16").reshape(snapshot_shape(n))
    assert sha(raw.tobytes()) == row["sha256"]
    v = float(row["nu"])
    r = test(raw, n, v)
    r["error_P"] = r["Hp"] - float(row["Fp_pressure"])
    r["error_geometry"] = 2 * v * r["G"] - float(row["Dp_strain"]) - float(row["Dp_transport"])
    error = max(abs(r[k]) for k in r if k.startswith("error") or k in ("trace_rms", "T1"))
    assert error < 1e-8, (run, c, j, error)
    return dict(run=run, case=c, j=j, t=row["t"], **r)


def original():
    left, right = [
        json.loads((ROOT.parent / q / "results.json").read_text())
        for q in ("physics_gradient_geometry", "physics_geometry_dynamics")
    ]
    assert len(left) == len(right) == 16
    result = []
    for a, b in zip(left, right):
        assert (a["path"], a["file"], a["t"]) == (b["path"], b["file"], b["t"])
        vis = a["nu"]
        V = 2 * vis * a["T_component_stretch"]
        B = 2 * vis * a["T_spatial_distortion"]
        Dp = vis * a["Nd_direct"]
        assert abs(b["geometry"] - a["T_geometry"]) < 1e-10
        assert (
            abs(
                b["total"]
                - sum(
                    b[k] for k in ("stretch", "rotation", "pressure", "heterogeneity", "viscosity")
                )
            )
            < 1e-10
        )
        result.append(
            dict(
                run=a["path"],
                file=a["file"],
                t=a["t"],
                nu=vis,
                Y=a["F"] - a["D"],
                F=a["F"],
                D=a["D"],
                Dp=Dp,
                V=V,
                B=B,
                diffusion=Dp - V - B,
                Hpar=b["pressure_vortex_production"],
                KH=b["pressure"],
                KJ=b["heterogeneity"],
                Gp=b["direct_galerkin"],
                k2=a["k2"],
                k2p=a["scale_rate"],
            )
        )
    write(DATA / "original_geometry.csv", result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--all", type=Path)
    p.add_argument("--jobs", type=int, default=3)
    args = p.parse_args()
    original()
    series = rows("fields.csv")
    if not args.all:
        series = [r for r in series if r["run"] == "n48d1" and int(r["j"]) in EXAMPLES[r["case"]]]
    values = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for i, r in enumerate(pool.map(job, [(args.all, x) for x in series])):
            values.append(r)
            if i % 100 == 0:
                print(i, r["case"], r["t"], flush=True)
    if args.all:
        write(DATA / "geometry.csv", values)
    else:
        ref = {(a["case"], int(a["j"])): a for a in rows("geometry.csv") if a["run"] == "n48d1"}
        for val in values:
            a = ref[val["case"], val["j"]]
            for k, v in val.items():
                if k not in ("case", "run"):
                    np.testing.assert_allclose(float(a[k]), float(v), rtol=1.0e-10, atol=2.0e-10)
    print("Geometry checked", len(values))
