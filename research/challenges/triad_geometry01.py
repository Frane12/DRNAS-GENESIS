"""Finite angular coefficient audit; not a replacement for the full mixed bound."""
from fractions import Fraction as F
from itertools import product
import json,sys
N=int(sys.argv[1])
# Cubic low-mode set, exact squared angular factor for each fixed q.
modes=[p for p in product(range(-N,N+1),repeat=3) if any(p)]
rows=[]
for q in [(1,0,0),(1,1,0),(1,1,1),(1,2,3),(16,0,1),(16,16,1)]:
    q2=sum(v*v for v in q)
    s=F(0);zero=0
    for p in modes:
        p2=sum(v*v for v in p);dot=sum(a*b for a,b in zip(p,q))
        a=1-F(dot*dot,p2*q2)
        assert 0<=a<=1
        s+=a;zero+=a==0
    # Cubic symmetry implies sum sin^2(theta)=2/3 times mode count.
    assert s==F(2*len(modes),3)
    rows.append(dict(q=q,parallel_modes=zero,old_squared_sum=len(modes),angular_squared_sum=str(s),ratio_squared=str(s/len(modes))))
print(json.dumps(dict(status="EXACT_FINITE_ANGULAR_IDENTITY",N=N,rows=rows,scope="fixed q, unweighted full cubic low-mode set; Cauchy-Schwarz angular factor only; no full mixed-triad replacement or high-tail change"),indent=2))
