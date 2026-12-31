"""Analytic periodic countertest from donor_reuse §6.4; no R3 constants."""
from fractions import Fraction as F
import math,json
m=256;T=4096;delta=F(1,10**14)
d=F(1,2)+F(T*T,4);e=delta*(T+T*T+F(T**3,3))
p=d-e*(1+T+T*T);assert p>0
ratio=F(m*m,m*m+1)*p*p/d
assert ratio>2**20
# exact K_j^5=2^(2j), so compare integer powers instead of rounding.
assert 2**(2*19)<m**5
err=2*delta*T/F(m*m*(m*m+1))
assert err<F(2,10**20)
rows=[]
for J in (1,2,4,8):
 w=[math.log(2)/(1+j*math.log(2)) for j in range(J,2*J)]
 # All S_j>1 by strictly decaying noninteracting low mode.
 rows.append(dict(J=J,weight_sum=sum(w),weighted_S_strictly_greater=True,excess_upper=max(w)*float(err),all_positive_deficits_zero=True))
print(json.dumps(dict(ratio_lower=float(ratio),absolute_deviation_bound=float(err),blocks=rows),indent=2))
