"""Conditional on the mixed stretching inequality in FULL-BOUND01.
Normalize a^2+b^2=1. Rational parametrization a=2t/(1+t^2),
b=(1-t^2)/(1+t^2), 0<=t<=1.
Bound a+a^2*b+2*a*b^2 by interval arithmetic on every cell.
"""
from fractions import Fraction as F
import json
def a(t):return 2*t/(1+t*t)
def b(t):return (1-t*t)/(1+t*t)
rows=[]
for N in (128,1024,8192):
    lo=F(0);hi=F(0)
    for i in range(N):
        l=F(i,N);r=F(i+1,N)
        al,ar,bl,br=a(l),a(r),b(r),b(l)
        lo=max(lo,al+al*al*br+2*al*br*br)
        hi=max(hi,ar+ar*ar*br+2*ar*br*br)
    assert lo<=hi and hi< F(2155,1000)
    rows.append(dict(cells=N,lower=str(lo),upper=str(hi),upper_decimal=float(hi),relative_to_old_candidate=float(hi/(1+F(2000,1732)))))
print(json.dumps(dict(status="EXACT_JOINT_POLYNOMIAL_BOUND",rows=rows,scope="conditional on FULL-BOUND01 inequality and Fourier normalization; no core replacement"),indent=2))
