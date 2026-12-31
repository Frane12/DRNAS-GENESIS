"""Exact complex Fourier convolution. No Galerkin cutoff for the Taylor coefficients."""
from sympy.polys.domains import QQ_I as Q
import json
from pathlib import Path
from itertools import product
K=[(1,0,0),(0,1,0),(1,1,0),(1,0,1),(0,1,-1),(0,0,1)]
# Stored Gaussian integers. No floating point arithmetic in contractions.
seeds=[
 [(1,1-1j,-1-1j),(1+1j,-1+1j,-1j),(-1j,-1-1j,-1-1j),
  (1+1j,1j,-1j),(1j,-1j,1),(-1,1+1j,1+1j)],
 [(1+1j,-1+1j,-1),(-1-1j,1,-1-1j),(1j,-1j,-1j),
  (1-1j,1,0),(1+1j,-1,1-1j),(-1j,1-1j,1)]]
zero=(Q.zero,)*3
def dot(x,y):return sum((a*b for a,b in zip(x,y)),Q.zero)
def scale(c,x):return tuple(c*a for a in x)
def neg(k):return tuple(-i for i in k)
def plus(x,y):return tuple(a+b for a,b in zip(x,y))
def sq(k):return sum(j*j for j in k)
def proj(k,x):
    return plus(x,scale(-dot(x,k)/Q(sq(k)),k)) if sq(k) else x
def adv(X,Y,target=None):
    out={}
    for (p,x),(q,y) in product(X.items(),Y.items()):
        r=plus(p,q)
        if target is not None and neg(r) not in target:continue
        d=Q(0,1)*dot(x,q)
        if d:out[r]=plus(out.get(r,zero),scale(d,y))
    return {k:x for k,x in out.items() if x!=zero}
def contraction(X,Y,Z):
    temp=adv(Y,Z,X)
    val=-sum((Q(sq(k))*dot(x,temp.get(neg(k),zero)) for k,x in X.items()),Q.zero)
    assert not val.y
    return val.x
def P(X):return contraction(X,X,X)
def slope(X,Y):return contraction(Y,X,X)+contraction(X,Y,X)+contraction(X,X,Y)
def test(rows):
    U={}
    for k,h in zip(K,rows):
        h=[Q(int(z.real),int(z.imag)) for z in h]
        a=tuple((k[i-2]*h[i-1]-k[i-1]*h[i-2])/Q(2) for i in range(3))
        U[k]=a
        U[neg(k)]=tuple(Q(z.x,-z.y) for z in a)
    pressure={k:plus(x,scale(Q(-1),proj(k,x))) for k,x in adv(U,U).items()}
    pressure={k:x for k,x in pressure.items() if x!=zero}
    B={k:scale(-Q(1)/Q(2),proj(k,x)) for k,x in adv(U,pressure).items()}
    B={k:x for k,x in B.items() if x!=zero}
    S={k:scale(Q(-1),proj(k,x)) for k,x in adv(pressure,B).items()}
    assert all(not dot(k,x) for data in (U,B,S) for k,x in data.items())
    assert (0,0,0) not in pressure and (0,0,0) not in B
    a,b,c,d=P(U),P(B),slope(B,S),slope(U,B)
    assert min(a,b,c)>0
    return {k:str(x) for k,x in zip(['P(U)','P(B2)','DP(B2)[S3]','DP(U)[B2]'],[a,b,c,d])}
if __name__=='__main__':
    data=[test(x) for x in seeds]
    assert data[0]['DP(U)[B2]'].startswith('-') and not data[1]['DP(U)[B2]'].startswith('-')
    print(data)
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n')
