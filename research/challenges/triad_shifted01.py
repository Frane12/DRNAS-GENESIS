"""Diagnostic for shifted convolution kernel, not full mixed C_N."""
from fractions import Fraction as F
from itertools import product
import json,sys
N=int(sys.argv[1]); K=2*N
rows=[]
for q in [(1,0,0),(N,0,0),(N,N,0),(N,N,N)]:
    q2=sum(x*x for x in q)
    # exact outward rounding of each summand to fixed rational grid
    scale=10**12; scalar=angular=0
    for p in product(range(-K,K+1),repeat=3):
        p2=sum(x*x for x in p)
        r2=sum((x-y)**2 for x,y in zip(p,q))
        if not p2 or not r2:continue
        dot=sum(x*y for x,y in zip(p,q))
        den=p2*r2
        scalar+=(scale+den-1)//den
        a=scale*(p2*q2-dot*dot); b=den*p2*q2
        angular+=(a+b-1)//b
    # |p-q| >= |p|/2 outside cube K, since |q| <= sqrt(3)N
    # is not guaranteed by K=2N; use |q| <= 7N/4,
    # hence |p-q| >= |p|/8. Tail <=64 sum |p|^-4.
    tail=64*F(88,7)/(K+F(1,2))*(1+F(1,K+1))**4
    assert angular<=scalar
    rows.append(dict(q=q,scalar_finite_upper=str(F(scalar,scale)),angular_finite_upper=str(F(angular,scale)),tail_upper=str(tail),angular_total_upper=str(F(angular,scale)+tail)))
print(json.dumps(dict(status="SHIFTED_KERNEL_BOUND",N=N,K=K,rows=rows,scope="one shifted kernel; conservative exterior; no full mixed constant replacement"),indent=2))
