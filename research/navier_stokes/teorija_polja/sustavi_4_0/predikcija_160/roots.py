"""Rational checks for the DFT roots and the 7 point quadrature."""

from fractions import Fraction as F
import math
from functools import lru_cache
import numpy as np


@lru_cache(None)
def roots(n):
    def atan(x):
        return sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(32))

    pi = F("3.141592653589793238462643383279")
    assert abs(pi - 16 * atan(F(1, 5)) + 4 * atan(F(1, 239))) + 20 * F(1, 5) ** 65 < F(
        1, 10**29
    )
    assert F(7**81, math.factorial(81)) < F(1, 10**29)

    def get(j):
        x = 2 * pi * j / n
        v = F(1)
        a, b = v, F(0)
        for k in range(1, 81):
            v *= x / k
            if k % 2:
                b += v
            else:
                v = -v
                a += v
        z = complex(float(a), float(b))
        assert abs(F(z.real) - a) + abs(F(z.imag) - b) < F(19, 10**17)
        return z

    return np.array([get(i) for i in range(n)])


def gauss():
    def poly(x):
        return (429 * x**7 - 693 * x**5 + 315 * x**3 - 35 * x) / 16

    def dp(x):
        return (3003 * x**6 - 3465 * x**4 + 945 * x**2 - 35) / 16

    # Positive weights on [0,1] bounded from above.
    nodes = np.polynomial.legendre.leggauss(7)[0]
    out = []
    for a in nodes:
        t = float((1 + a) * 0.5)
        x = 2 * F(t) - 1
        e = F(1, 10**14)
        assert poly(x - e) * poly(x + e) < 0 and abs(x) + e < 1
        # The sum of absolute coefficients of P7'' is less than 2200.
        assert abs(dp(x)) > 2200 * e
        w = 1 / ((1 - (abs(x) + e) ** 2) * (abs(dp(x)) - 2200 * e) ** 2)
        out.append((t, math.ceil(w * 10**10)))
    assert all(b[0] - a[0] > 0.01 for a, b in zip(out, out[1:]))
    return out
