#!/usr/bin/env python3
"""Independent exact full-support Taylor expansion on the initial slab."""
from fractions import Fraction as F
from collections import defaultdict
from math import isqrt
import json
D=10**12
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def axpy(out,a,c):
    for k,v in a.items():
        for i in range(3):out[k][i]+=c*v[i]
def clean(a):return {k:tuple(v) for k,v in a.items() if any(v)}
def B(a,b):
    out=defaultdict(lambda:[F(0)]*3)
    for p,v in a.items():
        for q,w in b.items():
            d=dot(v,q)
            if d:
                k=add(p,q)
                for i in range(3):out[k][i]+=d*w[i]
    r={}
    for k,v in out.items():
        if not any(k):assert not any(v);continue
        d=dot(k,v)/dot(k,k);w=tuple(x-d*y for x,y in zip(v,k))
        if any(w):r[k]=w
    return r
def norm(a,s):
    n=0
    for k,v in a.items():
        z=dot(v,v)*F(dot(k,k))**s
        x=isqrt(z.numerator*D*D//z.denominator)
        if x*x*z.denominator<z.numerator*D*D:x+=1
        assert x*x*z.denominator>=z.numerator*D*D
        n+=x
    return F(n,D)
def taylor(r,h,p):
    U={}
    for j,k in enumerate(((0,0,1),(1,0,0),(0,1,0))):
        for sign in (-1,1):
            v=[F(0)]*3;v[j]=-sign*r/2;U[tuple(sign*x for x in k)]=tuple(v)
    cs=[U];cache={}
    def conv(i,j):
        if (i,j) not in cache:cache[i,j]=B(cs[i],cs[j])
        return cache[i,j]
    for n in range(p):
        a=defaultdict(lambda:[F(0)]*3)
        for k,v in cs[n].items():
            for i in range(3):a[k][i]-=dot(k,k)*v[i]
        for j in range(n+1):axpy(a,conv(j,n-j),1)
        cs.append({k:tuple(h*x/(n+1) for x in v) for k,v in clean(a).items()})
    for c in cs:
        assert all(dot(k,v)==0 and c[tuple(-x for x in k)]==tuple(-x for x in v) for k,v in c.items())
    res=F(0);integral=F(0);rows=[]
    for n in range(2*p+1):
        a=defaultdict(lambda:[F(0)]*3)
        if n<p:axpy(a,cs[n+1],F(n+1)/h)
        if n<=p:
            for k,v in cs[n].items():
                for i in range(3):a[k][i]+=dot(k,k)*v[i]
        for i in range(max(0,n-p),min(p,n)+1):axpy(a,conv(i,n-i),-1)
        a=clean(a);z=norm(a,-1)
        if n<p:assert not a
        res+=z;integral+=h*z/(n+1)
        rows.append(dict(degree=n,modes=len(a),upper=str(z)))
    return dict(r=str(r),h=str(h),p=p,terms=[len(c) for c in cs],residual_upper=str(res),residual_decimal=float(res),integral_upper=str(integral),integral_decimal=float(integral),rows=rows)
if __name__=='__main__':
    rows=[taylor(F(5,2),F(1,32),p) for p in (1,2,3,4,5)]
    expected=['2.555922998964','0.209918385678','0.021781980744','0.002274577194','0.000202535730']
    assert [F(r['residual_upper']) for r in rows]==list(map(F,expected))
    for r in rows:print('NS_DB08_INITIAL',json.dumps(r),flush=True)
    with open('ns_db08_initial.json','w') as f:json.dump(dict(rows=rows,universal_regularity='UNKNOWN',scope='One exact untruncated initial Taylor slab, not a series convergence proof'),f,indent=2)
