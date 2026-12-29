"""Independent formula tests for (22), (26), (28) and (31). No DNS or proof by sampling."""

import itertools
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent


def clock():
    pi = sp.pi
    r, a = sp.symbols("r a", positive=True)
    radial = sp.integrate(4 * pi * r**2 / (1 + r**2) ** 3, (r, 0, sp.oo))
    assert sp.simplify(radial - pi**2 / 4) == 0
    sharp = (
        (sp.Rational(3, 2)) ** sp.Rational(2, 3) / 3 ** sp.Rational(1, 3)
    ) ** sp.Rational(3, 2)
    hy = sharp / sp.sqrt(2 * pi)
    cp = sp.simplify(4 / (3 * sp.sqrt(6)) * hy**3 * sp.sqrt(radial))
    assert sp.simplify(cp - 1 / (16 * sp.sqrt(pi))) == 0
    d = cp * a ** sp.Rational(3, 4) - a
    dmax = sp.simplify(d.subs(a, sp.solve(sp.diff(d, a), a)[0]))
    assert dmax == 27 / (2**24 * pi**2)
    # The Euler-Lagrange estimate has squared L2 scaling 1/Z.
    radial2 = sp.integrate(4 * pi / (a**2 + r**2) ** 2, (r, 0, sp.oo))
    assert sp.simplify(radial2 - pi**2 / a**3) == 0
    x, y = sp.symbols("x y", real=True)
    w = sp.cos(y) + sp.sin(x + y)
    density = (sp.diff(w, x, 2) + sp.diff(w, y, 2)) * sp.cos(x) * sp.diff(w, y)
    mean = sp.integrate(density, (x, 0, 2 * pi), (y, 0, 2 * pi)) / (4 * pi**2)
    assert mean == sp.Rational(1, 4)
    return {
        "D_H": float(dmax),
        "K_H": float(sp.log(2) / (2 * dmax)),
        "P_periodic": str(mean),
    }


def bernoulli():
    # Keep a nonzero residual, so the signs of both pressure and drift are tested.
    x, y, z, b = sp.symbols("x y z b", real=True)
    pos = sp.Matrix([x, y, z])
    v = sp.Matrix(
        [sp.sin(x) * sp.cos(y) * sp.cos(z), -sp.cos(x) * sp.sin(y) * sp.cos(z), 0]
    )
    pressure = (sp.cos(2 * x) + sp.cos(2 * y)) * (2 + sp.cos(2 * z)) / 16
    drift = v + b * pos
    A = v.jacobian(pos)

    def grad(f):
        return sp.Matrix([sp.diff(f, q) for q in pos])

    def lap(f):
        return sum(sp.diff(f, q, 2) for q in pos)

    def op(f):
        return -lap(f) + drift.dot(grad(f))

    def reduce_trig(f):
        return sp.trigsimp(sp.expand(sp.expand_trig(f)))

    assert A.trace() == 0
    assert reduce_trig(lap(pressure) + (A * A).trace()) == 0
    curl = sp.Matrix([A[2, 1] - A[1, 2], A[0, 2] - A[2, 0], A[1, 0] - A[0, 1]])
    R = v.applyfunc(op) + b * v + grad(pressure)
    Q = pressure + v.dot(v) / 2 + b * pos.dot(v)
    defect = reduce_trig(op(Q) + curl.dot(curl) - drift.dot(R))
    assert defect == 0
    return {"bernoulli_defect": str(defect)}


def moments():
    # Integrate at transported nodes, including the 7-dimensional Jacobian.
    rng = np.random.default_rng(719)
    n = 1200
    r = rng.uniform(0.1, 0.8, (n, 1))
    y, z = rng.normal(size=(2, n, 3))

    def field(t, x):
        return np.stack(
            (np.sin(x[:, 1] + t[:, 0]), np.cos(x[:, 2]), np.sin(x[:, 0])), axis=1
        )

    def product(x, y):
        return (x * y).sum(axis=1, keepdims=True)

    def positive(y, z, t):
        u = field(t, y + z) - field(t, y)
        return np.maximum(product(z, u), 0) * product(u, u)

    shape = positive(y, z, -r)
    assert 0 < np.count_nonzero(shape) < n
    rr = product(y, y) + product(z, z)
    phi = np.exp(-r - rr / 5)
    errors = []
    for a in (0.0, 0.1, 1.3):
        predicted = (shape * phi * (6 * a - 1 - 2 * a * r - 2 * a * rr / 5)).mean()

        def transported(h, a=a):
            scale = np.exp(a * h)
            R, Y, Z = scale**2 * (r + h), scale * y, scale * z
            t = h - R / scale**2
            du = (field(t, (Y + Z) / scale) - field(t, Y / scale)) / scale
            f = np.maximum(product(Z, du), 0) * product(du, du)
            test = np.exp(-R - (product(Y, Y) + product(Z, Z)) / 5)
            return (test * f).mean() * scale**8

        h = 2e-5
        diff = (
            8 * (transported(h) - transported(-h))
            - transported(2 * h)
            + transported(-2 * h)
        ) / (12 * h)
        errors.append(float(abs(diff - predicted)))
    assert max(errors) < 1e-9
    return {"transport_max_error": max(errors)}


def switches():
    # A finite pulse, two fronts, varying test and an incomplete final interval.
    x, w = np.polynomial.legendre.leggauss(32)
    errors = []
    wrong = []
    for stop in (0.36, 0.68, 1.0):
        points = sorted({0.0, stop, *[q for q in (0.2, 0.4, 0.7, 0.9) if q < stop]})
        net = bad = 0.0
        for start, end in itertools.pairwise(points):
            t = (end - start) / 2 * x + (end + start) / 2
            g = np.clip((t - 0.2) / 0.2, 0, 1) - np.clip((t - 0.7) / 0.2, 0, 1)
            gp = ((t >= 0.2) & (t < 0.4)) * 5 - ((t >= 0.7) & (t < 0.9)) * 5
            chi = 0.3 + 0.1 * t**2
            L = 0.1 + 0.4 * t
            integrand = (gp * chi + g * 0.2 * t) * L + g * chi * 0.4
            weight = w * np.exp(3 * 0.4 * t) * (end - start) / 2
            net += weight @ (integrand + 3 * 0.4 * g * chi * L)
            bad += weight @ integrand
        gend = np.clip((stop - 0.2) / 0.2, 0, 1) - np.clip((stop - 0.7) / 0.2, 0, 1)
        edge = (
            math.exp(3 * 0.4 * stop) * gend * (0.3 + 0.1 * stop**2) * (0.1 + 0.4 * stop)
        )
        errors.append(float(abs(net - edge)))
        wrong.append(float(abs(bad - edge)))
    assert max(errors) < 1e-13 and min(wrong) > 1e-4
    return {"storage_error": max(errors), "min_error_omitting_volume": min(wrong)}


def loop():
    # A curve in four positive coordinates, not a velocity field.
    t, h = sp.symbols("t h", real=True)

    def shape(s):
        return sp.Matrix(
            [1 + sp.cos(s) / 2, 1 - sp.cos(s) / 2, 1 + sp.sin(s) / 2, 1 - sp.sin(s) / 2]
        )

    f = shape(t)
    gap = sp.trigsimp(1 - f.dot(shape(t + h)) / f.dot(f))
    assert sp.trigsimp(gap - (1 - sp.cos(h)) / 9) == 0
    g = (sp.cos(t) - sp.Rational(1, 2)) ** 2
    L = sp.Rational(1, 2) + sp.sin(t) / 4
    interval = (t, -sp.pi / 3, sp.pi / 3)
    work = sp.simplify(sp.integrate(g * sp.diff(L, t), interval))
    returned = sp.simplify(sp.integrate(-L * sp.diff(g, t), interval))
    assert sp.simplify(work - returned) == 0 and float(work) > 0
    return {"cycle_work": str(work), "cycle_numeric": float(work), "gap": str(gap)}


if __name__ == "__main__":
    results = {
        test.__name__: test() for test in (clock, bernoulli, moments, switches, loop)
    }
    print(json.dumps(results, indent=2))
    if (HERE / "repeat_checks.json").is_file():
        old = json.loads((HERE / "repeat_checks.json").read_text())
        for test, items in results.items():
            for key, actual in items.items():
                expected = old[test][key]
                if isinstance(actual, str):
                    assert actual == expected
                else:
                    assert math.isclose(actual, expected, abs_tol=1e-9, rel_tol=1e-12)
