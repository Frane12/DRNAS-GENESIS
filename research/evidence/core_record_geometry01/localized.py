"""Exact Fourier moments of a localized, divergence-free trigonometric initial field."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb,lcm,sqrt
import json
from pathlib import Path
import argparse

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))

def coefficients(m,h):
    modes=[((0,0,1),(-F(6,5),0,0)),((1,0,0),(0,-4,0)),
           ((0,1,0),(0,0,-4)),((1,1,0),(0,0,-4))]
    # A(mx)/m times the separable window ((1+cos x)/2)^h on each coordinate.
    A=defaultdict(lambda:[F(0)]*3)
    weights={j:F(comb(2*h,h+j),4**h) for j in range(-h,h+1)}
    for k,b in modes:
        a=[F(v,2*m*dot(k,k)) for v in cross(k,b)]
        for sign in (-1,1):
            for d in product(weights,repeat=3):
                n=tuple(m*sign*ki+di for ki,di in zip(k,d))
                w=weights[d[0]]*weights[d[1]]*weights[d[2]]
                for i in range(3): A[n][i]+=w*a[i]
    U={n:cross(n,a) for n,a in A.items()}
    U={n:v for n,v in U.items() if any(v)}
    den=lcm(*(x.denominator for v in U.values() for x in v))
    U={n:tuple(int(x*den) for x in v) for n,v in U.items()}
    return den,U

def moments(m,h):
    den,U=coefficients(m,h)
    omega={n:tuple(-x for x in cross(n,v)) for n,v in U.items()}
    assert all(dot(n,v)==0 and U[tuple(-x for x in n)]==tuple(-x for x in v) for n,v in U.items())
    E=F(sum(dot(v,v) for v in U.values()),2*den**2)
    Z=F(sum(dot(w,w) for w in omega.values()),2*den**2)
    Q=F(sum(dot(n,n)*dot(w,w) for n,w in omega.items()),den**2)
    triple=0
    for (a,b,c),p in omega.items():
        for q,u in U.items():
            r=omega.get((-a-q[0],-b-q[1],-c-q[2]))
            if r is not None:
                triple-=dot(p,u)*dot(q,r)
    W=F(triple,den**3)
    return E,Z,Q,W,len(U)

def audit(m,h,nu):
    E,Z,Q,W,count=moments(m,h)
    target=F(309,25)
    amp2=target/E
    # G>1 iff W > sqrt(Z^3)/2 + nu Q / sqrt(amp2).
    x2=Z**3/4;y2=nu**2*Q**2/amp2
    remainder=W**2-x2-y2
    strict=(W>0 and remainder>0 and remainder**2>4*x2*y2)
    G=2*(float(W)-float(nu*Q)/sqrt(float(amp2)))/float(Z)**1.5
    return dict(m=m,window_power=h,nu=str(nu),modes=count,raw_E=str(E),raw_Z=str(Z),raw_Q=str(Q),
                raw_W=str(W),amp_squared=str(amp2),physical_E_per_V=str(target),
                G=G,exact_exceeds_half_rms=bool(strict))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path);args=p.parse_args()
    res=[audit(3,0,F(1,50)),audit(5,0,F(1,50)),audit(3,1,F(1,50)),audit(5,1,F(1,50)),
         audit(5,2,F(1,50)),audit(5,2,F(1,200))]
    for row in res: print(row['m'],row['window_power'],row['nu'],row['G'],row['exact_exceeds_half_rms'],flush=True)
    assert res[1]['exact_exceeds_half_rms'] is False
    assert all(v['exact_exceeds_half_rms'] for v in res[-2:])
    if args.out: args.out.write_text(json.dumps(res,indent=2)+"\n")
