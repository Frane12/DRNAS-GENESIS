"""Independent exact rational replay of the velocity-band weight and exponents.
No trajectory, CORE admission or analytic theorem verification."""
from fractions import Fraction as F

checks = 0
for L in range(1, 41):
    for m in range(0, 5*L+1):
        a = min(2*L, max(L, m))
        # Integrate lambda/m on [L,a] by the exact linear trapezoid.
        q = F((a-L)*(a+L), 2*m) if m else F(0)
        assert 0 <= q <= min(F(3*m,8), F(3*L,4))
        if m <= L:
            assert q == 0
        if m == 2*L:
            assert q == F(3*L,4)
        checks += 1
for p in range(4, 129):
    beta = F(p-3, 3*(p-1))
    exp = lambda b: (2-F(2,p))*b-F(2,3)+F(2,p)
    assert exp(beta) == 0
    assert exp(beta + F(1,1000)) > 0
    assert exp(beta - F(1,1000)) < 0
    checks += 3
assert (2-F(2,9))*F(1,4)-F(2,3)+F(2,9) == 0
assert 3*F(2,9)-F(2,3) == 0
print("independent_fraction_checks", checks, "PASS; arithmetic only")
