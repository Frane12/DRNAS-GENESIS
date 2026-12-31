"""Exact Taylor coefficients of simultaneous direct pressure and renewal.
No Galerkin cutoff. Uses the independent six-mode controls from exact.py.
Root independently computed all rational values with BigInt arithmetic.
"""
from exact import Q,K,seeds,plus,scale,proj,adv,neg,dot,zero,P,slope
import json

def pair(X,Y):
    v=sum((dot(x,Y.get(neg(k),zero)) for k,x in X.items()),Q.zero)
    assert not v.y
    return v.x

def curl(U):
    out={}
    for k,x in U.items():
        out[k]=tuple(Q(0,1)*(k[i-2]*x[i-1]-k[i-1]*x[i-2]) for i in range(3))
    return out

def test(rows):
    U={}
    for k,h in zip(K,rows):
        h=[Q(int(z.real),int(z.imag)) for z in h]
        a=tuple((k[i-2]*h[i-1]-k[i-1]*h[i-2])/Q(2) for i in range(3))
        U[k]=a; U[neg(k)]=tuple(Q(z.x,-z.y) for z in a)
    g={k:plus(x,scale(Q(-1),proj(k,x))) for k,x in adv(U,U).items()}
    g={k:x for k,x in g.items() if x!=zero}
    B={k:scale(-Q(1)/Q(2),proj(k,x)) for k,x in adv(U,g).items()}
    B={k:x for k,x in B.items() if x!=zero}
    S={k:scale(Q(-1),proj(k,x)) for k,x in adv(g,B).items()}
    omega=curl(U)
    Jd=-pair(adv(omega,omega),B)
    Jr=slope(B,S)
    return dict(P=str(P(U)),direct_coefficient=str(Jd),renew_coefficient=str(Jr))
if __name__=='__main__':
    data=[test(x) for x in seeds]
    assert data[0]['direct_coefficient']=='39467/3600'
    assert data[1]['direct_coefficient']=='-4171/1200'
    assert all(not x['renew_coefficient'].startswith('-') for x in data)
    print(json.dumps(data,indent=2))
