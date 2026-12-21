from fractions import Fraction as F
from math import isqrt
import json,sys
N=int(sys.argv[1]); rows=[]
for K in (2*N,4*N,8*N):
    base=F(88,7)/(K+F(1,2))*(1+F(1,K+1))**4
    for q in [(1,0,0),(N,0,0),(N,N,0),(N,N,N)]:
        s=sum(x*x for x in q); M=10**9
        r=F(isqrt(s*M*M)+1,M)
        assert r*r>=s and r<K+1
        factor=F(2,3)/(1-r/(K+1))**2
        old=64*base; new=factor*base
        assert new<old
        rows.append(dict(K=K,q=q,old=str(old),new=str(new),ratio=str(new/old)))
print(json.dumps(dict(status="ANALYTIC_EXTERIOR_BOUND",N=N,rows=rows,scope="shifted kernel exterior only; radial majorant and cubic symmetry; no mixed C_N replacement"),indent=2))
