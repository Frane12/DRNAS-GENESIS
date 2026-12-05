#!/usr/bin/env python3
"""Pre-admission arithmetic checks only; no NS trajectory or native SAT."""
from fractions import Fraction as F
from itertools import product
import json


def band(m, l):
    if m <= l:
        return F(0)
    return (min(m, 2*l)**2-l*l)/(2*m)


def primitive(m, l):
    if m <= l:
        return F(0)
    if m <= 2*l:
        return (m-l)**2/2
    return l*m-3*l*l/2


def main():
    counts = dict(band=0, endpoint=0, adaptive=0, critical=0, negative=0)
    for i, j in product(range(1, 17), range(129)):
        l, m = F(i, 8), F(j, 16)*F(i, 8)
        b, J = band(m, l), primitive(m, l)
        assert 0 <= b <= min(3*m/8, 3*l/4)
        assert 0 <= J <= m*m/6
        if m > l:
            # Independently integrate lambda and (m-lambda) at upper endpoint.
            q = min(m, 2*l)
            assert b*m == (q-l)*(q+l)/2
            assert J == (q-l)*(2*m-q-l)/2
        else:
            assert b == J == 0
        counts['band'] += 1
    # Variables are powers of 2. Compare in exponent space exactly,
    # including non-unit E0, viscosity, and measured tail fractions.
    for e, v, z in product(range(-4, 5), range(-3, 4), range(0, 25, 3)):
        U, ell = 3*v-e, e-2*v
        L = U+z
        mu0, R0 = U+F(z,3), ell-F(z,3)
        # Endpoint low coefficient, and separated far coefficient.
        assert 2*mu0+F(e,3)-F(2,3)*L == 4*v-e
        assert F(5,3)*e-4*R0-F(4,3)*L == 4*v-e
        counts['endpoint'] += 1
        for j, g, h in product(range(0, 13, 3), repeat=3):
            # J_L/(2E0)=2^-j; G_{L/2}/G=2^-g;
            # J_mu/(2E0)=2^-h. Constants 2 absorbed in universal C.
            mu = mu0+F(j,6)+F(g,4)
            R = R0-F(h,4)-F(j,6)-F(g,4)
            low = 2*mu+F(e-j,3)-F(2,3)*L-F(g,2)
            far = e-h+F(2,3)*(e-j)-4*R-F(4,3)*L-g
            assert low == far == 4*v-e
            assert mu >= mu0 and R <= R0
            counts['adaptive'] += 1
    for z in range(1, 97):
        # Critical-core scaling MODEL: J_L,J_mu fractions ~ z^-1;
        # high-gradient fraction ~ 1, not a trajectory.
        mu = F(z,3)+F(z,6)
        R = -F(z,3)-F(z,4)-F(z,6)
        assert mu == F(z,2) and R == -F(3*z,4)
        assert R > -z
        counts['critical'] += 1
    # Negative arithmetic controls: too aggressive thresholds no longer
    # give the claimed energy budget by these estimates.
    for n in range(1, 65):
        d = F(n, 64)
        assert 2*(F(1,3)+d)-F(2,3) > 0
        assert 4*(F(1,3)+d)-F(4,3) > 0
        assert 2*d > 0 and 4*d > 0
        counts['negative'] += 1
    result = dict(counts=counts, scope='arithmetic only; no CLMS proof or PDE solver', native_CORE='NOT_RUN', analytic_review='PENDING', universal_regularity='UNKNOWN')
    print(json.dumps(result, sort_keys=True))


if __name__ == '__main__':
    main()
