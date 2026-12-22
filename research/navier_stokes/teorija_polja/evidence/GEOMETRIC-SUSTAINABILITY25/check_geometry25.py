"""Exact rational checks for local viscous signs and record loss prefactors."""
from fractions import Fraction as Q

# Coefficient of s² in (1−s²/2)^3(1+s²)^−2, and (1+s)^3.
assert 2 * (3 * Q(-1, 2) - 2) == -7
assert 2 * 3 == 6

# Constant alignment on the enstrophy-weighted probability space saturates
# Hölder; choose Z/M a cube to test the 4/3 factors without floating point.
for j in range(1, 9):
    for k in range(j, 10):
        Z, M, alpha = Q(j**3), Q(k**3), Q(5, 3)
        w3 = 2 * Z * alpha**3
        w4 = 2 * Z * alpha**4
        K = Q(j, k**4) * alpha
        loss = K * w4 / (3 * Z * w3)
        F_stretch = 2 * alpha / Z
        assert loss == F_stretch**2 * Q(j, k)**4 / 12
        for viscous_fraction in (Q(0), Q(1, 4), Q(1), Q(2)):
            Fplus = max(Q(0), (1-viscous_fraction) * F_stretch)
            assert loss >= Fplus**2 * Q(j, k)**4 / 12
print("GEOMETRIC25 exact rational sign and record-prefactor checks passed")
