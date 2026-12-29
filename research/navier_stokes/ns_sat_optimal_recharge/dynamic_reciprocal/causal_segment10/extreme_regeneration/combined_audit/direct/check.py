"""Independent finite tests for (10)–(23). No continuum or passage certification."""

import json
from pathlib import Path

import numpy as np


def relative_error(a, b):
    return float(np.max(np.abs(a - b)) / max(1.0, np.max(np.abs(a)), np.max(np.abs(b))))


def mellin_test():
    """Compare direct paired blocks with an exact real integral of rank-one masks."""
    rng = np.random.default_rng(907)
    gap = norm = 0.0
    for _ in range(128):
        m, n = 27, 21
        op = rng.normal(size=(m, n))
        op /= np.linalg.norm(op, 2)
        x, y = rng.uniform(-12, 12, m), rng.uniform(-12, 12, n)
        x[:3] = [-1, 0, 1]
        y[:3] = [-1, 0, 1]
        z = np.exp(x[:, None] - y[None, :])
        low = op * np.minimum(z, 1 / z)
        # 2 exp(2r-x-y), integrated on r <= min(x,y) by endpoint differences.
        prev = -np.inf
        real = np.zeros_like(op)
        for r in np.unique(np.r_[x, y]):
            l = np.where(x >= r, np.exp(r - x), 0)
            h = np.where(y >= r, np.exp(r - y), 0)
            real += (-np.expm1(2 * (prev - r))) * (l[:, None] * op * h[None, :])
            prev = r
        gap = max(gap, relative_error(low, real))
        norm = max(norm, float(np.linalg.norm(low, 2)))
        assert np.max(abs((op * z - real)[z <= 1])) < 2e-14
    assert gap < 1e-13 and norm <= 1 + 1e-13
    return {"cases": 128, "max_abs_gap": gap, "max_operator_norm": norm}


def make_field(n, seed):
    """Trigonometric polynomial with wave numbers at most 1 in each axis."""
    grid = np.indices((n, n, n)).reshape(3, -1).T
    x = 2 * np.pi * (grid + np.array([0.31, 0.27, 0.11])) / n
    k = (np.fft.fftfreq(n) * n)[grid]
    k2 = np.sum(k * k, axis=1)
    Q = k[:, :, None] * k[:, None, :] / np.maximum(k2[:, None, None], 1.0)
    Qkernel = np.fft.ifftn(Q.reshape(n, n, n, 3, 3), axes=(0, 1, 2)).real

    def transform(v):
        return np.fft.fftn(v.reshape((n, n, n) + v.shape[1:]), axes=(0, 1, 2)).reshape(
            v.shape
        )

    def back(v):
        return np.fft.ifftn(
            v.reshape((n, n, n) + v.shape[1:]), axes=(0, 1, 2)
        ).real.reshape(v.shape)

    def grad(v):
        return back(1j * transform(v)[:, :, None] * k[:, None, :])

    def lap(v):
        return back(-k2[:, None] * transform(v))

    rng = np.random.default_rng(seed)
    u = np.zeros_like(x)
    for K in np.ndindex(3, 3, 3):
        q = np.array(K) - 1
        if np.any(q):
            a = rng.normal(size=3)
            a -= q * (a @ q) / (q @ q)
            u += np.cos(x @ q + rng.uniform(-3, 3))[:, None] * a / 5
    A = grad(u)
    assert np.max(abs(np.trace(A, axis1=1, axis2=2))) < 1e-12
    G = (A @ u[..., None])[..., 0]
    qg = back((Q @ transform(G)[..., None])[..., 0])
    P = np.sum(lap(u) * G) / len(G)
    if P < 0:
        u, A, P = -u, -A, -P
    A2 = np.sum(lap(u) ** 2) / len(u)
    return grid, Qkernel, u, A, G, qg, grad, lap, P, A2


def inner(a, b):
    return float(np.sum(a * b) / len(a))


def outer(a, b):
    return a[:, :, None] * b[:, None, :]


def field_test(n, seed):
    grid, kernel, u, A, G, qg, grad, lap, P, A2 = make_field(n, seed)
    # Synthetic instantaneous coefficients. No sampled NS history is assumed.
    Z, U = inner(A, A), inner(u, u)
    g = np.linalg.norm(G, axis=1)
    e = G / g[:, None]
    r = outer(e, e)
    a = np.eye(3) - r
    DG = grad(G)
    N = np.sqrt(np.sum(A * A, axis=(1, 2)) + (Z / U) * np.sum(u * u, axis=1))
    s = g / N
    b, C, F, w = 0.08, 0.18, 0.43, 0.35
    assert g.min() < C < F < g.max()

    def weights(level):
        return np.array(
            [
                (g > level) / (g + b),
                np.log1p(np.maximum(g - level, 0) / (level + b)) / g,
            ]
        )

    def metric(d):
        return d[0, :, None, None] * r + d[1, :, None, None] * a

    wc, wf = weights(C), weights(F)
    j2 = np.divide(wf, wc, where=wc > 0, out=np.zeros_like(wc))
    j2[1] *= 0.25
    J, D = metric(np.sqrt(j2)), metric(np.sqrt(1 - j2))
    root = metric(np.sqrt(wc))
    BC = metric(wc) @ DG
    DC0 = inner(BC, DG)
    dF0 = inner(metric(wf * np.array([[1.0], [0.25]])) @ DG, DG)
    adv = -outer(qg, u) + outer(u, G - qg)
    speed = np.linalg.norm(u, axis=1)
    T0 = np.sqrt(w * wc) * speed[None, :]
    # Dense two-point formula for the spatial Leray projector on this grid.
    offsets = (grid[:, None, :] - grid[None, :, :]) % n
    Q = kernel[tuple(np.moveaxis(offsets, -1, 0))]
    QG = (Q @ G[None, :, :, None])[..., 0]
    assert relative_error(QG.sum(axis=1), qg) < 1e-13
    i = np.arange(len(u))
    err = bound = 0.0
    cases = []
    for ratio in (0.5, 1.0, 2.0):
        nu = ratio * P / A2
        visc = 2 * nu * (A @ A.transpose(0, 2, 1))
        T = adv + visc
        # Direct material source and negative tensor divergence, before testing.
        div = np.stack(
            [sum(grad(T[:, :, j])[:, i, j] for j in range(3)) for i in range(3)], axis=1
        )
        mix = sum((grad(A[:, :, j]) @ A[:, :, j, None])[..., 0] for j in range(3))
        R = (grad(qg) @ u[..., None] - A @ (G - qg)[..., None])[..., 0] - 2 * nu * mix
        diff = lap(u) - (G - qg) / (2 * nu)
        square = inner(G - qg, G - qg) / (4 * nu) - nu * inner(diff, diff)
        err = max(err, relative_error(-div, R), relative_error(P - nu * A2, square))
        Y = np.sqrt(w * nu) * (root @ DG)
        Xp = np.sqrt(w / nu) * (root @ adv)
        Xv = np.sqrt(w / nu) * (root @ visc)
        err = max(
            err,
            relative_error(inner(J @ Y, J @ Y), w * nu * dF0),
            relative_error(inner(D @ Y, D @ Y), w * nu * (DC0 - dF0)),
        )
        for B in (0.003, 0.08, 1.3, 17.0):
            Lp = np.zeros_like(Xp)
            Hp = np.zeros_like(Xp)
            for projection, t in zip((r, a), T0 / np.sqrt(nu), strict=True):
                z = t[:, None] * s[None, :] / B
                low = 1 / np.maximum(z, 1) ** 2
                for target, mask in ((Lp, low), (Hp, 1 - low)):
                    # Q and P use the same donor coefficient, including the diagonal.
                    neg = -(QG * mask[:, :, None]).sum(axis=1)
                    sol = mask[i, i, None] * G + neg
                    tensor = outer(neg, u) + outer(u, sol)
                    target += np.sqrt(w / nu) * (projection @ root @ tensor)
            err = max(err, relative_error(Lp + Hp, Xp))
            bound = max(bound, np.sqrt(inner(Lp, Lp)) / (2 * B * np.sqrt(Z)))
            assert bound <= 1 + 1e-12
            Lv = (
                Xv
                * np.minimum(
                    1, B * N / np.maximum(np.linalg.norm(Xv, axis=(1, 2)), 1e-30)
                )[:, None, None]
            )
            L0 = Lp + Lv
            H = Hp + Xv - Lv
            assert inner(L0, L0) <= (2 + np.sqrt(2)) ** 2 * B**2 * Z * (1 + 1e-13)
            for gamma0 in (0.0, 0.7) if ratio == 0.5 else (0.7,):
                corr = gamma0 * (P - nu * A2)
                vc = 0.001 * np.mean(np.maximum(g - C, 0)) / (b + C)
                direct = w * (inner(T, BC) - nu * DC0 + nu * dF0 - vc) + corr
                debit = D @ (Y - 0.5 * L0)
                raw = inner(Y, H) - inner(debit, debit) - w * vc + corr
                m = min(max(0, raw), B**2 * Z)
                high = max(0, raw - B**2 * Z) - max(0, -raw)
                DL = D @ L0
                via = high + m + 0.25 * inner(DL, DL) + inner(J @ Y, J @ L0)
                err = max(err, relative_error(direct, via))
                if corr > B**2 * Z / 2:
                    assert gamma0 > 0
                    tail = np.mean(g * g * (s > B * np.sqrt(nu / (2 * gamma0))))
                    assert tail > nu * B**2 * Z / gamma0
                cases.append([direct, high, corr, B * B * Z, w * nu * dF0])
    assert err < 1e-11
    data = np.array(cases)
    return {
        "grid": n,
        "seed": seed,
        "tests": len(cases),
        "max_scaled_error": err,
        "max_Lp_bound_ratio": float(bound),
        "recoveries_passing_trigger": int(
            np.count_nonzero(data[:, 2] > data[:, 3] / 2)
        ),
        "positive_residuals": int(np.count_nonzero(data[:, 1] > 0)),
        "negative_residuals": int(np.count_nonzero(data[:, 1] < 0)),
    }, data


def masks(data):
    """Test (19) with arbitrary disconnected masks and positive time weights."""
    rng = np.random.default_rng(451)
    ratios = []
    c0 = 2 + np.sqrt(2)
    for _ in range(512):
        dt = rng.exponential(size=len(data)) * (rng.random(len(data)) < 0.45)
        direct, high, _, price, retained = dt @ data
        bound = (1 + c0 * c0 / 4) * price + c0 * np.sqrt(price * retained)
        assert abs(direct - high) <= bound + 1e-12
        ratios.append(abs(direct - high) / bound)
    return {"cases": len(ratios), "largest_fraction": float(max(ratios))}


def boundaries():
    """Exact integration of piecewise linear storage and weight profiles for (11)."""
    rng = np.random.default_rng(727)
    # Includes two returns and one final unfinished drop. Only the complement is cut.
    ell = np.array([0.0, 0.3, 0.3, 0.3, 0.3, 0.5, 0.5, 0.5, 0.5, 0.5, 0.8, 0.8, 0.8])
    w = 1 / (1 + ell)
    storage = np.array(
        [0.0, 0.0, 0.2, 0.1, 0.0, 0.0, 0.5, 0.4, 0.1, 0.0, 0.0, 0.2, 0.4]
    )
    avg = 0.5 * (w[:-1] + w[1:])
    counts = neg = pos = 0
    worst = 0.0
    for _ in range(128):
        E = rng.uniform(0.0, 2.0, len(w))
        df = rng.uniform(0.0, 1.0, len(avg))
        K = avg * (np.diff(E) + df) - np.diff(storage)
        mask = rng.random(len(K)) > 0.5
        neg += int(np.sum((K < 0) & ~mask))
        pos += int(np.sum((K > 0) & ~mask))
        exact = np.cumsum(mask * K)
        n = np.cumsum(
            avg * df - 0.5 * (E[:-1] + E[1:]) * np.diff(w) + ~mask * np.maximum(-K, 0)
        )
        rhs = (
            w[1:] * E[1:] + n - E[0] - storage[1:] - np.cumsum(~mask * np.maximum(K, 0))
        )
        worst = max(worst, float(np.max(abs(exact - rhs))))
        counts += len(K)
    assert worst < 1e-12 and min(neg, pos) > 0
    return {
        "cuts": counts,
        "max_abs_error": worst,
        "negative_excluded": neg,
        "positive_excluded": pos,
    }


def main():
    fields = []
    data = []
    for seed in (12, 7381):
        for size in (7, 9):
            report, rows = field_test(size, seed)
            fields.append(report)
            data.append(rows)
    assert all(f["recoveries_passing_trigger"] > 0 for f in fields)
    assert all(
        min(f["positive_residuals"], f["negative_residuals"]) > 0 for f in fields
    )
    result = {
        "scope": "synthetic projection and sign checks only",
        "mellin": mellin_test(),
        "fields": fields,
        "masks": masks(np.vstack(data)),
        "boundaries": boundaries(),
    }
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    Path(__file__).with_name("checks.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
