#!/usr/bin/env python3
"""Exact arithmetic and independent polynomial replay, not an NS evolution."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product
import json

# Heat kernel bounds: E|X|^2=6t, E|X|^4=60t^2.
# Frobenius third derivative: 22/8 + 3*sqrt(18)/4 < 6.
assert 6 < 4**2
assert 60**3 < 22**4
assert 18 < F(17,4)**2
assert F(22,8) + F(3,4)*F(17,4) < 6
CH=2; CB=14; K=104*CB*CH
assert K == 2912
# pi<22/7 implies 4*pi/26<1/2.
assert F(4,26)*F(22,7) < F(1,2)
assert F(1,26**2) < F(1,64)
# Cone integral by two independent rational calculations.
cone = sum(F((-1)**i*comb(3,i),i+3) for i in range(4))
assert cone == F(factorial(2)*factorial(3),factorial(6)) == F(1,60)
C=F(1,30*K**3)
# pi/90 >= 1/30; C is a conservative lower threshold.
assert C>0
scaling=0
for le,ve in product(range(-8,9),repeat=2):
    L=F(2)**le; nu=F(2)**ve
    dt=nu/(64*CB**2*L**2)
    h=nu/(26*CB*L)**2
    assert h<dt
    grad=K*L**2/nu
    r=L/grad
    assert r==nu/(K*L)
    assert F(1,30)*L**3*r**3==C*nu**3
    # Scaled peak speed at 2L and the full band primitive.
    for i in range(17):
        m=L*(1+F(i,16))
        # integrate (m-lambda)^2/2 on [L,m]
        v=(m*m*(m-L)-m*(m*m-L*L)+(m**3-L**3)/3)/2
        assert v==(m-L)**3/6
    scaling+=1
ratio=0
for d,e in product([F(1,2)**i*C for i in range(-4,5)], [F(0),C/8,C/4,C/2]):
    lower=(1+(C-e)/d)**2
    assert lower>1
    assert d*d*lower==(d+C-e)**2
    ratio+=1
# Scalar ledger control: net work per step can be constant even though
# both ordinary dissipation and total duration are summable. Not a PDE field.
ledger=0
for j in range(1,65):
    L=F(2)**j
    assert sum(F(1,2**i) for i in range(1,j+1))==1-1/L
    assert sum(F(1,4**i) for i in range(1,j+1))==(1-F(1,4**j))/3
    assert L*(1/L)==1
    ledger+=1
print(json.dumps(dict(status='PASS',heat_kernel_constants=dict(C_H=CH,C_B=CB,gradient_constant=K),cone_integral=str(cone),net_recharge_lower=str(C),normalization_cases=scaling,band_primitive_cases=scaling*17,relative_gate_cases=ratio,scalar_ledger_controls=ledger,scope='arithmetic only; no trajectory or native solver',native_CORE='NOT_RUN',analytic_review='PENDING',universal_regularity='UNKNOWN'),sort_keys=True))
