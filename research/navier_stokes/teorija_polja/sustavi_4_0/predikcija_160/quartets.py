"""Finite-support phase observability in Q(i), with a fifth-order obstruction."""

import sys, json
from pathlib import Path
from itertools import product

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "integracija"))
import exact as e
from sympy import Matrix


def relations(k, m):
    out = []
    for a, b in product(range(-m, m + 1), repeat=2):
        r = (a * k + b, a - b, a, -a, -b)
        if 0 < sum(map(abs, r)) <= m and (a > 0 or a == 0 and b > 0):
            out.append(r)
    return out


def field(k, phase, eps=10):
    waves = [tuple(map(int, v)) for v in e.K]
    waves[3] = tuple(k * a + b + c for a, b, c in zip(*waves[:3]))
    assert abs(Matrix(waves[:3]).det()) == 1
    assert waves[4] == tuple(a - b for a, b in zip(*waves[:2]))
    amps = e.amplitudes["NEMESIS"].copy()
    if k == 2:
        amps[3] = (1, 1, 0)
    u = {}
    for p, A, c in zip(waves, amps, [1, 1, 1, phase, e.I / eps]):
        assert e.dot(p, A) == 0
        u[p] = tuple(e.Q(x) * c / 2 for x in A)
        u[tuple(-x for x in p)] = e.conj(u[p])
    return u


def calculate(u):
    def B(a, b):
        g = e.adv(a, b)
        return e.add(e.grad_part(g), e.scale(g, -1))

    n = B(u, u)
    nu = e.inner(u, n, 1) / e.inner(u, u, 2)
    assert nu > 0
    v = e.add(n, e.scale(u, -nu, 1))
    J = e.add(B(u, v), B(v, u), e.scale(v, -nu, 1))
    t = e.add(B(J, u), e.scale(B(v, v), 2), B(u, J), e.scale(J, -nu, 1))
    Zpp = 2 * (e.inner(v, v, 1) + e.inner(u, J, 1))
    Zppp = 2 * (3 * e.inner(v, J, 1) + e.inner(u, t, 1))
    P = lambda a, b, c: e.inner(a, B(b, c), 1)
    Q4 = 2 * (P(n, u, u) + P(u, n, u) + P(u, u, n))
    # Independently differentiate Z'=2(P-nu A2) twice.
    Ppp = (
        P(J, u, u)
        + P(u, J, u)
        + P(u, u, J)
        + 2 * (P(v, v, u) + P(v, u, v) + P(u, v, v))
    )
    assert Zppp == 2 * (Ppp - 2 * nu * (e.inner(v, v, 2) + e.inner(u, J, 2)))
    assert e.inner(u, v, 1) == 0
    return dict(
        nu=nu, Z=e.inner(u, u, 1), Zp=0, Zpp=Zpp, Zppp=Zppp, Q4=Q4, rest=Zpp - Q4
    )


def compare_inputs(u, b, m):
    # All tensor components follow since each mode differs by a scalar.
    phases = {}
    for p, x in u.items():
        i = next(i for i, v in enumerate(x) if v)
        phases[p] = b[p][i] / x[i]
        assert b[p] == e.times(phases[p], x)
    check = {}
    for d in range(2, m + 1):
        count = 0
        for seq in product(u, repeat=d - 1):
            p = tuple(-sum(v) for v in zip(*seq))
            if p not in u:
                continue
            phase = phases[p]
            for q in seq:
                phase *= phases[q]
            assert phase == e.Q.one
            count += 1
        check[d] = count
    return check


def main():
    report = {}
    for k, eps in [(1, 10), (2, 10000)]:
        row = {}
        for tag, z in [("plus", 1), ("minus", -1), ("i", e.I), ("minus_i", -e.I)]:
            row[tag] = calculate(field(k, z, eps))
            print(k, tag, {j: float(v) for j, v in row[tag].items()}, flush=True)
        a, b = row["plus"], row["minus"]
        i, j = row["i"], row["minus_i"]
        if k == 1:
            assert (
                a["Zpp"] - b["Zpp"] == 18
                and i["Zpp"] == j["Zpp"] == (a["Zpp"] + b["Zpp"]) / 2
            )
            assert a["Q4"] - b["Q4"] == 18
        else:
            assert i["Zpp"] == j["Zpp"] and i["Zppp"] * j["Zppp"] < 0
        row["relations"] = relations(k, k + 3)
        row["ordered_checks"] = compare_inputs(
            field(k, e.I, eps), field(k, -e.I, eps), k + 2
        )
        report[k] = row
    (HERE / "results/phase.json").write_text(
        json.dumps(report, indent=2, default=str) + "\n"
    )


if __name__ == "__main__":
    main()
