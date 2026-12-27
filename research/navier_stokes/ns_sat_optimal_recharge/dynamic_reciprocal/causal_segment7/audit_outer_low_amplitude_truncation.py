"""Exact rational identities underlying the fixed delta=1/3 shell selectors.
This tests algebra, not the analytic sublevel lemma or a PDE trajectory."""
from fractions import Fraction as F
from random import Random
rng=Random(20261225)
n=0
for _ in range(512):
    # Use twelfth-power positive inputs so every fractional power is exact.
    z0,a0,x0=(F(rng.randint(1,8),rng.randint(1,8)) for i in range(3))
    Z,A=z0**12,a0**12
    a=F(rng.randint(1,8),rng.randint(1,8))
    x=(1+x0)**12
    za4=(z0*a0)**3
    R=(Z+a)/(z0*a0)**9
    r=x*R
    L1=za4/x**2
    # A and Z twelve powers; for L2 cubed retain (Z+a) exactly.
    L2cubed=(Z+a)*(a0/z0)**6/x**3
    # First cost ^3 relative to (Z+a)^3 is x^-1.
    assert (r**3*(z0*a0)**21*L1**2)/(Z+a)**3 == 1/x
    # Second cost ^3: r² Z² A L2³/(Z+a)³ = x^-1.
    assert r**2*Z**2*A*L2cubed/(Z+a)**3 == 1/x
    W=(1+a/Z)*(1+x0)**28
    Kg=Z*za4/(Z+a)
    assert W/L1 == (1+x0)**52/Kg
    n+=3
print(f"{n} exact rational checks passed")
