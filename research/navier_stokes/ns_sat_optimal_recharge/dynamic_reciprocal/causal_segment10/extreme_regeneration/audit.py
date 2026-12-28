"""Separate full-complex conservative solver and tensor audit on a shifted grid."""

import json
from pathlib import Path

import numpy as np

from periodic import FACTORS, NU, Solver, metrics


def shifted(n=40, seed=290, dt=0.0025, phase=(0.3, 0.7, 0.4)):
    s = Solver(n)
    # Share only the initial polynomial, vary phase, solver, FFT and tensor algebra.
    k = np.stack(np.meshgrid(*([np.fft.fftfreq(n, 1 / n)] * 3), indexing="ij"), axis=-1)
    l = (k * k).sum(-1)
    mask = (l > 0) & (l <= ((n - 1) // 3) ** 2)
    k[abs(k) == n / 2] = 0
    kk = (k * k).sum(-1)
    Q = k[..., :, None] * k[..., None, :] / np.maximum(kk, 1)[..., None, None]
    P = np.eye(3) - Q

    def fr(x):
        return np.fft.fftn(x, axes=(0, 1, 2), norm="forward")

    def inv(x):
        return np.fft.ifftn(x, axes=(0, 1, 2), norm="forward").real

    def mv(a, b):
        return (a @ b[..., None])[..., 0]

    def outer(a, b):
        return a[..., :, None] * b[..., None, :]

    def norm(a):
        return np.linalg.norm(a, axis=-1)

    def sq(a):
        return (a * a).sum((-2, -1))

    u = fr(np.moveaxis(s.inv(s.initial(seed)), 0, -1))
    u *= np.exp(2j * np.pi * (k @ np.array(phase)) / n)[..., None]
    u *= mask[..., None]

    def rhs(a):
        v = inv(a)
        adv = mv(fr(outer(v, v)), 1j * k)
        return -mv(P, adv) * mask[..., None] - NU * l[..., None] * a

    rows = []
    for i in range(round(0.02 / dt) + 1):
        v = inv(u)
        A = inv(outer(u, 1j * k))
        G = mv(A, v)
        Z = sq(A).mean()
        g = norm(G)
        if i == 0:
            b = np.sqrt((g * g).mean())
            z0 = Z
            h = np.sqrt((v * v).sum(-1).mean())
        z = 1 + Z / z0
        e = G / g[..., None]
        dG = inv(outer(fr(G), 1j * k))
        tangent = np.eye(3) - outer(e, e)
        f = np.log1p(g / b) / g
        W = f[..., None, None] * tangent + outer(e, e) / (b + g)[..., None, None]
        B = W @ dG
        V = 2 * NU * (A @ A.swapaxes(-1, -2))
        ang = NU * (f * sq(tangent @ dG)).mean()
        D = NU * ((W @ dG) * dG).sum((-2, -1)).mean()

        def pt(Y, v=v):
            Yh = fr(Y)
            return outer(v, inv(mv(P, Yh))) - outer(inv(mv(Q, Yh)), v)

        TG = pt(G) + V
        rates = {}
        for m in FACTORS:

            def donor(p, g=g, m=m, b=b, z=z, e=e):
                return np.maximum(g - m * b * z**p, 0)[..., None] * e

            x, y = donor(0.2), donor(0.5)
            fast = norm(v) > m * h * z**0.375
            high = sq(B) > m * m * z0 / h**2
            large = sq(A) > m * m * z0
            L = pt(G - x) + V * (~large)[..., None, None]
            Te = (pt(x) + V * large[..., None, None]) * high[..., None, None]
            Te += pt(y) * (fast & ~high)[..., None, None]
            rate = (Te * B).sum((-2, -1)).mean() - 0.75 * ang
            cost = ((TG - Te) * B).sum((-2, -1)).mean() - 0.25 * D
            price = (
                sq(L).mean() / (NU * b)
                + np.abs(((TG - Te - L) * B).sum((-2, -1))).mean()
            )
            rates[str(m)] = {"rate": rate, "signed_cost": cost, "price": price}
        rows.append({"t": dt * i, "Z": Z, "split": rates})
        if i < round(0.02 / dt):
            a = rhs(u)
            c = rhs(u + dt * a / 2)
            d = rhs(u + dt * c / 2)
            u += dt * (a + 2 * c + 2 * d + rhs(u + dt * d)) / 6
    return rows


def checks():
    # Closed, open and initially positive excursions with internal zero crossings.
    z = metrics([0, 1, 2, 3], [1, -1, 1, 0])
    assert (
        z["episodes"] == 2
        and z["longest"] == 1.5
        and z["regenerated"] == 0.75
        and z["R"] == 0.5
    )
    # Solenoidal single shear, G=0.
    s = Solver(18)
    a = np.zeros((3, *s.l.shape), complex)
    a[0, 0, 1, 0] = a[0, 0, -1, 0] = 0.5
    _, vals, split = s.evaluate(a, NU, (1.0, 1.0, 1.0))
    assert vals["flux"] == vals["ang"] == vals["rad"] == 0 and all(
        x["rate"] == 0 for x in split.values()
    )
    # Same mesh and same coefficients. Check every gate, independently implemented.
    from periodic import trajectory

    primary, _ = trajectory(290, 24, 0.005, 0.02, 1)
    control = shifted(24, dt=0.005, phase=(0, 0, 0))
    worst = 0.0
    for p, c in zip(primary, control, strict=True):
        assert abs(p["Z"] - c["Z"]) < 1e-12
        for m in c["split"]:
            v, w = p["split"][m], c["split"][m]
            worst = max(
                worst,
                abs(v["rate"] - w["rate"]),
                abs(v["signed_cost"] - w["signed_cost"]),
                abs((v["young"] + v["abs_mid"]) / w["price"] - 1),
            )
    assert worst < 2e-12, worst
    print("independent agreement", worst)
    return worst


if __name__ == "__main__":
    out = {"max_error": checks(), "n": 40, "dt": 0.0025, "rows": shifted()}
    Path("independent.json").write_text(
        json.dumps(out, indent=1, allow_nan=False) + "\n"
    )
