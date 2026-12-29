"""One accepted periodic doubling. Recompute the pressure-bearing fields independently."""

import csv
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(1, str(BASE))
from diagnostic import Mesh, dot, norm

REF = json.loads(
    (BASE.parent / "nemesis_common_pressure_first_record.json").read_text()
)["lanes"]
PINS = json.loads((BASE / "combined_threshold_fall_rise_readback.json").read_text())[
    "source_zip_SHA256"
]
LANES = {"N320-primary": "Primary", "N320-half": "half", "N352-spatial": "spatial"}
Z0 = 1348.250064
U0 = 100.010016
NU = 1.0e-8
B = 206.47816435042228
LATTICE = (3, 4, 2)


def state(z, r):
    a = np.load(io.BytesIO(z.read(r["file"])))
    u, k = a["u"], a["k"]
    assert (
        hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()
        == r["sha"]
        == str(a["sha"])
    )
    assert float(a["t"]) == r["t"] and float(a["nu"]) == NU
    assert np.all(k % np.array(LATTICE) == 0)
    return u, k


def evaluate(mesh, coeff, idx, r, terminal):
    t = r["t"]
    k2, wt, end, b, Zb = terminal
    c = np.zeros((3, *mesh.l.shape), complex)
    c[(slice(None), *idx)] = coeff
    u = mesh.inv(c)
    A = [mesh.inv(1j * kj * c) for kj in mesh.k]
    G = sum(a * v for a, v in zip(A, u))
    gh = mesh.fr(G)
    qh = mesh.q(gh)
    q = mesh.inv(qh)
    h = G - q
    L = mesh.inv(-mesh.l * c)
    U = dot(u, u).mean()
    Z = sum(dot(a, a).mean() for a in A)
    A2 = dot(L, L).mean()
    P = dot(L, h).mean()
    Zp = 2 * (P - NU * A2)
    assert (
        abs(U - r["U"]) < 1e-8
        and abs(Z - r["Z"]) < 1e-8
        and abs(Zp - r["zprime"]) < 1e-7
    )
    assert abs(Z - r["M"]) < 1e-9 and Zp > 0  # F = barF, otherwise stop
    terminal_test = end * k2 * np.exp(-NU * (b - t) * k2) / np.sqrt(Zb)
    projected = (gh - qh)[(slice(None), *idx)]
    signed = -np.sum(wt * dot(terminal_test.conj(), projected)).real
    pairing = np.sum(wt * dot(terminal_test.conj(), coeff)).real
    del projected
    X = r["M"] / Z0
    z = 1 + Z / Z0
    w = 1 / (1 + np.log(X))
    rate = Zp / r["M"]
    wp = -w * w * rate
    f1 = B / 4 * X**0.4 * z
    f2 = B / 4 * z**1.25 * (U0 / U) ** 0.25
    F = f1 + f2
    Fp = f1 * (0.4 * rate + Zp / (Z0 + Z)) + f2 * (
        1.25 * Zp / (Z0 + Z) + 0.5 * NU * Z / U
    )
    a0 = B / 4 * X**0.4
    a1 = B / 4 * X**0.6
    a2 = B / 4 * (U0 / U) ** 0.25
    C = a0 + a1 + a2
    assert C < F
    Cp = (0.4 * a0 + 0.6 * a1) * rate + 0.5 * NU * Z / U * a2
    g = norm(G)
    e = G / np.where(g > 0, g, 1.0)
    # Material source via the product Laplacian, including mixed viscosity.
    press = np.zeros_like(g)
    deform = np.zeros_like(g)
    mix = mesh.inv(-mesh.l * gh)
    for j, kj in enumerate(mesh.k):
        press += u[j] * dot(e, mesh.inv(1j * kj * qh))
        deform -= h[j] * dot(e, A[j])
        mix -= A[j] * L[j] + u[j] * mesh.inv(-1j * kj * mesh.l * c)
    mixed = -NU * dot(e, mix)
    sigma = press + deform + mixed
    del c, mix, qh
    rows = {}
    for name, f, fp in (("F", F, Fp), ("C", C, Cp)):
        log = np.log1p(np.maximum(g - f, 0) / (f + B))
        angular = log / np.where(g > 0, g, 1.0)
        radial = (g > f) / (g + B)
        v = fp * np.maximum(g - f, 0) / (f + B)
        E = np.mean((g + B) * log - np.maximum(g - f, 0))
        dr = np.zeros_like(g)
        da = np.zeros_like(g)
        visc = np.zeros_like(g)
        T = np.zeros_like(g)
        V = np.zeros_like(u)
        for j, kj in enumerate(mesh.k):
            dg = mesh.inv(1j * kj * gh)
            gr = dot(e, dg)
            transverse = dg - e * gr
            dr += NU * radial * gr * gr
            da += NU * angular * dot(transverse, transverse)
            col = e * (radial * gr) + angular * transverse
            V += col * u[j]
            V[j] += dot(col, u)
            T += -u[j] * dot(q, col) + h[j] * dot(u, col)
            visc += 2 * NU * dot(sum(a * a[j] for a in A), col)
        del dg, gr, transverse, col
        Dr, Da = dr.mean(), da.mean()
        flux = T.mean() + visc.mean()
        rows[name] = {
            "level": f,
            "level_prime": fp,
            "E": E,
            "v": v.mean(),
            "Dr": Dr,
            "Da": Da,
            "q": flux,
            "q_material": np.mean(log * sigma),
            "pressure_hessian": np.mean(log * press),
            "deformation": np.mean(log * deform),
            "mixed_material": np.mean(log * mixed),
            "visc": visc.mean(),
        }
        if name == "F":
            K = log * sigma - 0.75 * da - v
            cap = NU * np.sqrt(Z0 / U0) * g**1.5 / np.sqrt(Z)
            m = np.minimum(np.maximum(K, 0), cap).mean()
            rows[name].update(
                m=m,
                K=K.mean(),
                K_plus=np.maximum(K, 0).mean(),
                K_minus=np.maximum(-K, 0).mean(),
            )
            del K, cap
        else:
            kappa = Z * Z / (U * A2)
            ratio = P / (NU * A2)
            mu = P / (A2 * (1 - kappa))
            hp = h - (P / A2) * L
            ht = h - mu * (L + (Z / U) * u)
            LC = np.mean(g * log)
            rows[name].update(
                hV=dot(h, V).mean(),
                LV=dot(L, V).mean(),
                uV=dot(u, V).mean(),
                perp=dot(hp, V).mean(),
                tangent=dot(ht, V).mean(),
                k=kappa,
                r=ratio,
                LC=LC,
                kinetic=-2 * mu * (Z / U) * LC,
                EC_gap=E - rows["F"]["E"],
            )
        del V, T, visc, da, dr, log, angular, radial, v
    return dict(
        t=t,
        sha=r["sha"],
        Z=Z,
        U=U,
        M=r["M"],
        P=P,
        A2=A2,
        Zp=Zp,
        w=w,
        wp=wp,
        pstar=NU**3 * P / Z**3,
        a=NU**4 * A2 / Z**3,
        clock=Z**2 / NU**3,
        pressure_norm=np.sqrt(dot(q, q).mean()),
        signed=signed,
        pairing=pairing,
        **rows,
    )


def run(folder, lane, n):
    src = folder / (lane + ".zip")
    assert hashlib.sha256(src.read_bytes()).hexdigest() == PINS[lane]
    refs = REF[LANES[lane]]
    path = HERE / (lane + "-" + str(n) + ".json")
    with zipfile.ZipFile(src) as z:
        native = list(
            csv.DictReader(io.StringIO(z.read("history_native.csv").decode()))
        )
        t, Z, M = [
            np.array([float(v[key]) for v in native]) for key in ("t", "Z", "record")
        ]
        assert (
            np.all(np.diff(t) > 0)
            and np.all(np.diff(Z) > 0)
            and np.max(abs(Z - M)) < 1e-9
        )
        assert np.flatnonzero(Z >= 2 * Z0).tolist() == [len(t) - 1]
        assert native[-1]["sha"] == refs[-1]["sha"] and t[-1] == refs[-1]["t"]
        bracket = json.loads(z.read("summary.json"))["first_passage"]
        assert bracket["refined_Zleft"] < 2 * Z0 <= bracket["refined_Zright"]
        assert t[-1] == bracket["refined_right"]
        last, k = state(z, refs[-1])
        first, k0 = state(z, refs[0])
        assert np.array_equal(k, k0) and n > 4 * np.max(abs(k))
        wt = np.where(k[:, 2] == 0, 1.0, 2.0)
        k2 = (k * k).sum(axis=1)
        old = np.exp(-NU * t[-1] * k2) * first
        new = last - old

        def ip(a, b):
            return np.sum(wt * k2 * dot(a.conj(), b)).real

        zb = ip(last, last)
        assert abs(zb - Z[-1]) < 1e-8 and abs(ip(first, first) - Z0) < 1e-8
        data = {
            "lane": lane,
            "n": n,
            "source": PINS[lane],
            "bracket": bracket,
            "native": len(t),
            "min_native_increment": np.min(np.diff(Z)),
            "B_native": simpson(Z**2 / NU**3, x=t),
            "B_trap": np.trapezoid(Z**2 / NU**3, x=t),
            "Zb": zb,
            "old2": ip(old, old),
            "fresh2": ip(new, new),
            "cross": 2 * ip(old, new),
            "signed_endpoint": ip(new, last) / np.sqrt(zb),
            "rows": [],
        }
        shape = tuple(n // d for d in LATTICE)
        mesh = Mesh(shape, LATTICE, 3)
        idx = tuple((k[:, j] // d) % shape[j] for j, d in enumerate(LATTICE))
        for ref in refs:
            coeff, keys = state(z, ref)
            assert np.array_equal(keys, k)
            row = evaluate(mesh, coeff, idx, ref, (k2, wt, last, t[-1], zb))
            data["rows"].append(row)
            print(lane, n, row["t"], row["signed"], row["F"]["q"], flush=True)
        path.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    for lane in LANES:
        run(Path(sys.argv[1]), lane, 480)
    run(Path(sys.argv[1]), "N320-primary", 432)
