"""CORE: independent convolution over Gaussian rationals, no spectral cutoff."""

import json
from itertools import product
from sympy import QQ_I as Q, QQ, symbols, diff, simplify, Rational
K = [[1,-1,-1],[0,1,1],[0,-1,0],[1,-1,0],[1,-2,-2]]

I = Q(0, 1)
zero = (Q.zero,) * 3
amplitudes = {
    "PDF": [(0, 1, -1), (-1, -1, 1), (-1, 0, 1), (1, 1, -1), (0, 1, -1)],
    "NEMESIS": [(-1, -2, 1), (0, -1, 1), (1, 0, 0), (-2, -2, 2), (0, 1, -1)],
}


def initial(tag, sign):
    u = {}
    for k, a, r in zip(K, amplitudes[tag], [1, 1, 1, sign, I / 10]):
        k = tuple(map(int, k))
        u[k] = tuple(Q(x) * r / 2 for x in a)
        u[tuple(-x for x in k)] = conj(u[k])
    return u


def conj(v):
    return tuple(Q(x.x, -x.y) for x in v)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def times(x, a):
    return tuple(x * y for y in a)


def add(*fs):
    out = {}
    for f in fs:
        for k, v in f.items():
            out[k] = plus(out.get(k, zero), v)
    return {k: v for k, v in out.items() if v != zero}


def adv(u, v):
    # Positive sign. Works also in non-solenoidal directions.
    out = {}
    for p, x in u.items():
        for q, y in v.items():
            k = plus(p, q)
            out[k] = plus(out.get(k, zero), times(I * dot(x, q), y))
    return add(out)


def grad_part(f):
    return {k: times(dot(k, x) / dot(k, k), k) for k, x in f.items() if any(k)}


def scale(f, c, j=0):
    return {k: times(c * dot(k, k) ** j, x) for k, x in f.items()}


def inner(f, h, j=0):
    return sum(dot(k, k) ** j * dot(conj(x), h.get(k, zero)).x for k, x in f.items())


def jet(tag, s):
    u = initial(tag, s)
    g = adv(u, u)
    p = grad_part(g)  # -grad p
    n = add(p, scale(g, -1))
    U, Z, A = [inner(u, u, j) for j in range(3)]
    P = inner(u, n, 1)
    nu = P / A
    visc = scale(u, -nu, 1)
    v = add(n, visc)
    dg = lambda h: add(adv(u, h), adv(h, u))
    t = dg(v)
    j = add(grad_part(t), scale(t, -1), scale(v, -nu, 1))
    assert all(dot(k, x) == Q.zero for f in [u, n, v, j] for k, x in f.items())
    dd = 2 * (inner(v, v, 1) + inner(u, j, 1))
    parts = [
        -2 * (inner(h, g, 1) + inner(u, dg(h), 1) + 2 * nu * inner(u, h, 2))
        for h in [scale(g, -1), p, visc]
    ]
    assert inner(v, u) == -nu * Z and inner(u, v, 1) == 0 and sum(parts) == dd
    assert inner(v, v) + inner(u, j) == 0 and inner(p, p) > 0
    # Tensors: all entries, including complex cross correlations.
    T = {
        (k, i, l): (conj(x)[i] * x[l], conj(x)[i] * v[k][l])
        for k, x in u.items()
        for i, l in product(range(3), repeat=2)
    }
    tri = {
        (k, h): tuple(a * b * c for a, b, c in product(x, y, conj(u[plus(k, h)])))
        for k, x in u.items()
        for h, y in u.items()
        if plus(k, h) in u
    }
    pp = {k: dot(conj(x), x).x / dot(k, k) for k, x in p.items()}
    row = dict(
        U=U,
        Z=Z,
        A2=A,
        P=P,
        nu=nu,
        Zpp=dd,
        channels=parts,
        grad_p2=inner(p, p),
        ut2=inner(v, v),
        count=[len(f) for f in [u, g, v, j]],
    )
    return row, T, tri, pp


def symbol():
    x = symbols("x", positive=True)
    # x=(rho/k)^3; test the derivatives of both terms independently
    b = (1 + x) ** (-Rational(1, 3)) + x / 3
    assert simplify(-3 * x * diff(b, x) - x * ((1 + x) ** (-Rational(4, 3)) - 1)) == 0
    assert simplify(diff(b, x, 2) - Rational(4, 9) * (1 + x) ** (-Rational(7, 3))) == 0
    assert b.subs(x, 0) == 1 and diff(b, x).subs(x, 0) == 0


def check():
    symbol()
    report = {}
    for tag in amplitudes:
        a, t, b, p = jet(tag, 1)
        c, r, d, q = jet(tag, -1)
        assert t == r and b == d and b and a["nu"] == c["nu"] > 0
        assert a["Zpp"] * c["Zpp"] < 0
        gap = [y - x for x, y in zip(a["channels"], c["channels"])]
        if tag == "PDF":
            assert [a[k] for k in ("U", "Z", "A2", "P", "nu")] == [
                QQ(501, 100),
                QQ(1009, 100),
                QQ(2281, 100),
                QQ(3, 10),
                QQ(30, 2281),
            ]
            assert gap == [13, -6, 0] and c["Zpp"] - a["Zpp"] == 7 and p != q
        else:
            assert p == q and c["Zpp"] - a["Zpp"] == -18
        report[tag] = dict(
            plus=a,
            minus=c,
            delta=gap,
            equal_pressure_spectrum=p == q,
            equal_tensor_entries=len(t),
            equal_ordered_triples=len(b),
        )
    print(json.dumps(report, indent=2, default=str))


if __name__ == "__main__":
    check()

