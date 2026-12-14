"""QUARTER-POOL56: exact all-x rational cover of the 4-adic strain constant.
No DNS, no universal product premise. Standard library only.
"""
from fractions import Fraction as F
from math import isqrt, pi
import json
from pathlib import Path
D=10**14; N=16000; split=F(17,16); c=F(11,8)
def rootup(a):
    assert a>=0
    b=F(isqrt(a.numerator*D*D//a.denominator)+1,D)
    assert b*b>=a
    return b
# Monotone dual slopes for full, separate partial and grouped partial bands.
q=F(2*1023,15)
assert split**5-1>10*q/4**6
assert (1-F(1,1024))/40>q/4**12
assert F(3,2)*(1+F(1,4)+F(1,16)+F(1,64))<2
assert F(3069,10)==F(1023,5)*F(3,2)
A=rootup(F(3069,10))
maxima={'pooled':F(0),'separate':F(0)}
counts={'pooled':0,'separate':0}
for i in range(3*N):
    a=1+F(i,N); b=a+F(1,N)
    if b<=split:
        group='pooled'
        bound=(A/240+rootup(F(8,5)*(b**5-F(1,1024))))/a**2
    else:
        assert a>=split
        group='separate'
        bound=(A/15+rootup(F(2,5)*(b**5-1)))/a**2
    assert bound<c
    maxima[group]=max(maxima[group],bound); counts[group]+=1
# The 4-adic ceiling is better than the crude dyadic ceiling /2.
C4_pi2=15/c**2
C2_pi2=F(5000000,412923)
assert C4_pi2==F(960,121) and C4_pi2>C2_pi2/2
# Exact bounded nonvanishing product example (not a trajectory): a_j=1,
# x_0=1, initial-tail budget=1, then all x_j<=2 < C4 even with pi>3.
assert 2<C4_pi2*9
# The same argument does not imply continuation for arbitrary P_n.
# Negative control: x_j=1000, P_n=1, eps_j=0 does not meet threshold.
assert 1000>C4_pi2*F(22,7)**2
out={'scope':'exact rational interval proof on R3; no DNS; conditional continuation criterion','c':str(c),'split':str(split),'rational_intervals':sum(counts.values()),'counts':counts,'max_upper':{k:str(v) for k,v in maxima.items()},'max_upper_decimal':{k:float(v) for k,v in maxima.items()},'margin_exact':str(c-max(maxima.values())),'C4_over_pi2':str(C4_pi2),'C4_decimal':float(C4_pi2)*pi*pi,'C2_over_2_decimal':float(C2_pi2/2)*pi*pi,'relative_improvement_exact':str(2*C4_pi2/C2_pi2-1),'relative_improvement_pct':100*float(2*C4_pi2/C2_pi2-1)}
print(json.dumps(out,indent=2))
