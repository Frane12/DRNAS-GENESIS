"""Rational regression for QUANTILE-STRAIN05; algebraic, not NS DNS."""
from fractions import Fraction as F
from random import Random
import json
from pathlib import Path
# 1105 sqrt(129)/(128 pi) / (sqrt(65)*cstar) <=
# 3315 sqrt(129)/(65536 sqrt(65)) < 1/14, using cstar >=512/(3 pi).
assert 3315**2*129*14**2 < 65536**2*65
# Low strain Fourier integral: coefficient squared =129/(128^2*pi^2).
assert (F(1,8)**4+2*F(1,8)**2)/4 == F(129,128**2)
a0=F(18990617,5898240)
rng=Random(4505)
checks=0
for _ in range(2000):
    k=F(rng.randint(1,50),rng.randint(1,10)); H=F(rng.randint(1,50),100)
    nu=F(rng.randint(1,20),10); sigma=F(rng.randint(0,100),100)
    b=F(rng.randint(0,500),10)
    # Normalized upper envelope after smallness, with BH=b*k^2*H.
    raw=sigma*b+F(15,14)*sigma-2*max(F(0),b-4)
    for rho in (F(0), (2-sigma)/2, 2-sigma):
        cap=F(71,14)*sigma+4*rho
        assert raw+rho*b<=cap
        checks+=1
    assert max(F(0),raw)<=F(71,14)*sigma
    assert raw<=(8+F(15,14)*sigma)-(2-sigma)*b
    # Maximum attained at b=4 in the scalar upper envelope, not in a PDE claim.
    assert sigma*4+F(15,14)*sigma==F(71,14)*sigma
    # Energy payment: kH <= Z/2, R_+ divided by k.
    Z=2*k*H+F(rng.randint(0,100),10)
    Rbar=a0*nu*k*k*H*max(F(0),raw)
    assert Rbar/k<=a0*nu*F(71,14)*sigma*Z/2
    checks+=4
# Extra split H=H_low+H_z. Rational unit-circle parametrization for sqrt(t), sqrt(1-t).
for _ in range(2000):
    v=F(rng.randint(0,100),100)
    sqt=2*v/(1+v*v); sql=(1-v*v)/(1+v*v); t=sqt*sqt
    assert sqt*sqt+sql*sql==1
    sigma=F(rng.randint(0,100),100); b=F(rng.randint(0,500),10)
    raw=sigma*sqt*(b+t)+sigma*t*sql/14-2*max(F(0),b-4)
    for rho in (F(0),(2-sigma*sqt)/2,2-sigma*sqt):
        cap=sigma*sqt*(4+t)+sigma*t*sql/14+4*rho
        assert raw+rho*b<=cap<=sigma*(5+F(1,1960))+4*rho
        checks+=2
    checks+=1
out=dict(scope='exact rational algebraic envelope; not PDE',seed=4505,fixtures=4000,inequalities=checks,low_strain_constant_squared_without_pi='129/16384',relative_coefficient_cap='1/14',positive_expenditure_coefficient=str(a0*F(71,56)),full_signed_expenditure_coefficient=str(a0*F(127,56)),split_positive_coefficient=str(a0*(5+F(1,1960))/4))
Path(__file__).with_name('result.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
