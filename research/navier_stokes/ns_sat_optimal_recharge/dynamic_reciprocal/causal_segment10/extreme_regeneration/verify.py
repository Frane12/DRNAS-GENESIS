"""Regression checks independent of the stored quadratures."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from audit import checks
from periodic import NU, Solver


def price():
    # A complete cycle, two incomplete ends, two troughs, variable energy.
    # Z=2+cos(t), U'= -2nu Z, W=positive part of sin(2t).
    def U(t):
        return 2 - 2 * NU * (2 * t + np.sin(t))

    def Z(t):
        return 2 + np.cos(t)

    def W(t):
        return max(np.sin(2 * t), 0.0)

    def S(t):
        return U(t) * W(t) / (2 * NU)

    def y(t):
        return Z(t) * np.sin(2 * t)

    def deriv(t):
        return U(t) / NU * np.cos(2 * t) * (np.sin(2 * t) > 0) - max(-y(t), 0.0)

    a, b = 0.27, 7.3
    cuts = [i * np.pi / 2 for i in range(1, 5)]
    direct = quad(y, a, b)[0]
    by_parts = S(a) - S(b) + quad(deriv, a, b, points=cuts)[0]
    assert abs(direct - by_parts) < 1.0e-10
    for delta in (0.0, 0.125, 0.25):
        for j in (1, 2):
            left = quad(lambda t, power=j * delta: Z(t) * (U(0) / U(t)) ** power, 0, b)[
                0
            ]
            right = (
                U(0)
                / (2 * NU * (1 - j * delta))
                * (1 - (U(b) / U(0)) ** (1 - j * delta))
            )
            assert abs(left - right) < 1.0e-10


def material():
    # Band-limited t=0. All polynomial products below fit on this grid.
    s = Solver(24)
    u = s.initial(290)
    v = s.inv(u)

    def grad(a):
        return np.stack([s.inv(1j * k * a) for k in s.k], axis=1)

    def mv(A, x):
        return np.einsum("ij...,j...->i...", A, x)

    def outer(a, b):
        return a[:, None] * b[None, :]

    A = grad(u)
    G = mv(A, v)
    gh = s.fr(G)
    pg = -s.inv(s.q(gh))
    H = G + pg
    ut = s.rhs(u)
    assert np.max(abs(s.inv(ut) + H + NU * s.inv(s.l * u))) < 1.0e-12
    V = 2 * NU * np.einsum("ik...,jk...->ij...", A, A)
    T = outer(pg, v) + outer(v, H) + V
    div = sum(s.inv(1j * k * s.fr(T[:, j])) for j, k in enumerate(s.k))
    left = mv(grad(ut), v) + mv(A, s.inv(ut)) + mv(grad(gh), v) + NU * s.inv(s.l * gh)
    strong = -mv(grad(s.fr(pg)), v) - mv(A, pg) - mv(A, G)
    for k in range(3):
        strong -= 2 * NU * mv(grad(1j * s.k[k] * u), A[:, k])
    assert np.max(abs(left + div)) < 1.0e-11 and np.max(abs(left - strong)) < 1.0e-11
    # Compare q and J' against a centered Eulerian variation of entropy.
    # Smooth non-polynomial factors have a residual spatial quadrature error.
    errs = []
    for n in (24, 48):
        mesh = Solver(n)
        x = mesh.initial(290)
        y = mesh.rhs(x)
        refs, val, _ = mesh.evaluate(x, NU)
        eps = 1.0e-5
        phis = [
            mesh.evaluate(x + t * y, NU, refs, factors=())[1]["Phi"]
            for t in (eps, -eps)
        ]
        errs.append(abs((phis[0] - phis[1]) / (2 * eps) + val["rad"] - val["Jrate"]))
    assert errs[-1] < errs[0] and errs[-1] < 1.0e-5, errs
    print(
        "material residual",
        np.max(abs(left + div)),
        np.max(abs(left - strong)),
        "entropy errors",
        errs,
    )


def localized():
    # Moving-level entropy with genuinely negative and positive F' on the same input.
    rng = np.random.default_rng(42)
    G = rng.normal(size=(3, 2048))
    Y = rng.normal(size=G.shape)
    b = 0.57
    F = 1.2
    g = np.linalg.norm(G, axis=0)

    def phi(g, F):
        x = np.maximum(g - F, 0.0)
        return (b + F + x) * np.log1p(x / (b + F)) - x

    for drift in (-4.0, 0.0, 4.0):

        def total(t, drift=drift):
            return phi(np.linalg.norm(G + t * Y, axis=0), F + t * drift).mean()

        psi = G / g * np.maximum(np.log((g + b) / (F + b)), 0)
        direct = (psi * Y).sum(axis=0).mean() - drift / (F + b) * np.maximum(
            g - F, 0
        ).mean()
        h = 1e-6
        assert abs((total(h) - total(-h)) / (2 * h) - direct) < 2e-9
    # The two exponents in the localized low cost at the causal threshold.
    for U in np.logspace(-12, 0, 20):
        for Z in np.logspace(-12, 12, 30):
            z = 1 + Z
            cap = z**1.25 / U**0.25
            assert cap ** (2 / 3) * (U * Z) ** (1 / 6) <= z * (1 + 1e-12)
            for rho in (0.01, 0.1, 1.0, 10.0):
                x = g * cap * 10
                w = np.maximum(np.sqrt(x + b) - np.sqrt(cap + b), 0)
                assert np.all(
                    x <= (1 + rho) * w * w + np.minimum(x, (1 + 1 / rho) * (b + cap))
                )


def archive():
    for path in Path().glob("N*.json"):
        rows = json.loads(path.read_text())
        old = json.loads(Path("../material_G_matched_full.json").read_text())["lanes"][
            path.stem
        ]["rows"]
        for a, b in zip(rows, old, strict=True):
            assert a["sha"] == b["sha"] and a["t"] == b["t"]
            for k, j in [
                ("ang", "angular_D"),
                ("rad", "radial_D"),
                ("flux", "flux"),
                ("Phi", "Phi"),
                ("Jrate", "Jrate"),
            ]:
                assert abs(a[k] - b[j]) < 1.0e-9, (k, a[k] - b[j])


if __name__ == "__main__":
    checks()
    price()
    material()
    localized()
    archive()
    print("checks passed")
