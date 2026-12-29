"""Rational enclosures. Exact unforced phase examples, conditional MIX implication."""

from fractions import Fraction as F
import math
from quartets import field, e
from flow import save, OUT, json


def up(x):
    return F(math.ceil(x * 10**13), 10**13)


def root(x, n=2):
    if not x:
        return F(0)
    # Floating point only proposes a candidate.
    v = F(math.ceil(float(x) ** (1 / n) * 10**12) + 1, 10**12)
    assert v**n >= x
    return v


def exp_up(x):
    assert 0 <= x < 8
    # Positive geometric majorant after the 20th term.
    return up(
        sum(x**k / math.factorial(k) for k in range(20))
        + x**20 / math.factorial(20) / (1 - x / 21)
    )


def control(a, b, c, d, h, R, A, A0):
    a, b, c, d, h, R, A, A0 = map(F, (a, b, c, d, h, R, A, A0))
    M = 4 * a + 6 * b / R + 4 * c / R**2 + d / R**3
    C = 12 * root(R**5)
    L = exp_up(M * h)
    den = 1 - 7 * C * A * (L - 1) / M
    assert den > 0
    E = up(A * L / den)
    e0 = up(A0 * exp_up(a * h))
    e3 = up(E * R**3)
    e1 = root(e0**2 * e3, 3)
    e2 = root(e0 * e3**2, 3)
    return dict(M=M, C=C, den=den, E=E, e0=e0, e1=e1, e2=e2, e3=e3, A1=C * E)


def error(r, a, nu, D4, first):
    return up(
        2
        * (
            first
            + (3 * a + r["A1"]) * r["e1"] ** 2
            + nu * (2 * D4 * r["e0"] + r["e2"] ** 2)
        )
    )


def serial(r):
    return {k: str(x) for k, x in r.items()}


def B(a, b):
    g = e.adv(a, b)
    return e.add(e.grad_part(g), e.scale(g, -1))


def num(x):
    return F(str(x))


def H(u, j):
    return root(num(e.inner(u, u, j)))


def W(u, j):
    return sum(
        root(num(e.dot(e.conj(v), v).x) * int(e.dot(k, k)) ** j) for k, v in u.items()
    )


def phase_pair(sign, h):
    u = field(1, sign)
    N = B(u, u)
    nu = e.inner(u, N, 1) / e.inner(u, u, 2)
    v = e.add(N, e.scale(u, -nu, 1))
    J = e.add(B(u, v), B(v, u), e.scale(v, -nu, 1))
    vv = B(v, v)
    # q(s)=u+s v. r(s)=-s J-s^2 B(v,v). True L1 upper bounds to any t<=h.
    D = [W(u, j) + h * W(v, j) for j in range(1, 5)]
    R = 5

    def A(j):
        return h * h * H(J, j) / 2 + h**3 * H(vv, j) / 3

    r = control(*D, h, R, A(0) + A(3) / R**3, A(0))
    y1 = num(2 * (e.inner(v, v, 1) + e.inner(u, J, 1)))
    y2 = num(2 * (e.inner(v, J, 1) + e.inner(u, vv, 1)))
    y3 = num(2 * e.inner(v, vv, 1))
    # P = - integral d_i u_j d_j u_k d_i u_k
    err = error(
        r,
        D[0],
        num(nu),
        H(u, 4) + h * H(v, 4),
        3 * D[0] * (H(u, 1) + h * H(v, 1)) * r["e1"],
    )
    Yerr = up(err + abs(y2) * h**2 + abs(y3) * h**3)
    assert Yerr < h * abs(y1)
    return serial(
        dict(
            h=h,
            R=R,
            a=D[0],
            b=D[1],
            c=D[2],
            d=D[3],
            nu=nu,
            slope=y1,
            linear=h * y1,
            error=Yerr,
            **r
        )
    )


def mix():
    h = F(2611, 10**6)
    R = 150
    # Hypotheses, to be distinguished from machine interval verification of FFTs.
    a, b, c, d = 80, 21000, 670000, 27000000
    r0 = F(6, 100000)
    r3 = 55
    r = control(a, b, c, d, h, R, h * root(r0**2 + F(r3, R**3) ** 2), h * r0)
    err = error(r, F(a), F(1, 250), 32000, 130 * r["e0"])
    ref = json.loads((OUT / "bound80.json").read_text())
    assert ref["h"] < float(h) and all(t < k for t, k in zip(ref["D"], [a, b, c, d]))
    assert ref["endpoint"]["D4"] < 32000 and ref["endpoint"]["DP"] < 130
    for j, val in [(0, r0), (3, r3)]:
        assert sum(x["w"] * x["R" + str(j)] ** 2 for x in ref["residual"]) < float(
            val**2
        )
    assert F("7.25993") < F(str(ref["endpoint"]["Y"])) < F("7.25994")
    return serial(dict(error=err, **r))


if __name__ == "__main__":
    result = {"mix_conditional": mix()}
    for sign in [1, -1]:
        result[str(sign)] = phase_pair(sign, F(3, 10000))
    for k, r in result.items():
        print(k, {j: float(F(t)) for j, t in r.items()})
    save("certificate.json", result)
