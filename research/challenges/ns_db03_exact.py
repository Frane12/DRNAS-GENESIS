#!/usr/bin/env python3
"""Exact rational adaptive Duhamel bridge for a cyclic 3D periodic family.
Analytic lemmas in companion note; no universal or novelty claim.
"""
from fractions import Fraction as F
from collections import Counter, defaultdict
import json
from ns_db02_exact import dot, check_real_solenoidal, nonlinear

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def bilinear(a,b):
    n=defaultdict(lambda:[F(0)]*3)
    for p,c in a.items():
        for q,d in b.items():
            k=add(p,q)
            for j in range(3):n[k][j]+=dot(c,q)*d[j]
    out={}
    for k,c in n.items():
        if not any(k):
            assert not any(c)
            continue
        z=dot(k,c)/dot(k,k)
        w=tuple(x-z*y for x,y in zip(c,k))
        if any(w):out[k]=w
    check_real_solenoidal(out)
    return out

def combine(a,b):
    zero=(F(0),)*3
    return {k:v for k in a.keys()|b.keys() if any(v:=add(a.get(k,zero),b.get(k,zero)))}

def fourier():
    U={}
    for j,k in enumerate(((0,0,1),(1,0,0),(0,1,0))):
        for s in (-1,1):
            v=[F(0)]*3;v[j]=F(-s,2)
            U[tuple(s*x for x in k)]=tuple(v)
    check_real_solenoidal(U)
    Q=nonlinear(U)
    assert Q==bilinear(U,U)
    S=combine(bilinear(U,Q),bilinear(Q,U))
    W=bilinear(Q,Q)
    assert len(U)==6 and all(dot(k,k)==1 and dot(v,v)==F(1,4) for k,v in U.items())
    assert len(Q)==12 and all(dot(k,k)==2 and dot(v,v)==F(1,16) for k,v in Q.items())
    groups=lambda a:Counter(dot(v,v)/dot(k,k) for k,v in a.items())
    assert groups(S)=={F(1,320):12,F(1,16):6}
    assert groups(W)=={F(1,1152):24}
    # X_-1(Q)=3/sqrt(2), S=3/2+12/sqrt(320), W=24/sqrt(1152).
    assert F(2122,1000)**2>F(9,2)
    assert ((F(2171,1000)-F(3,2))/12)**2>F(1,320)
    assert (F(708,24000))**2>F(1,1152)
    return dict(modes={k:len(v) for k,v in dict(U=U,Q=Q,S=S,W=W).items()},
      bounds=dict(Q="2.122",S="2.171",W="0.708"),all_mode_convolution=True)

def envelope(a,steps=3000):
    D=10**12
    def ceilq(x):return F(-((-x.numerator*D)//x.denominator),D)
    h=F(1,1000);e=F(1);y=F(0);delta=F(1,100)
    maxcap=F(0);trace=[]
    for i in range(steps):
        t=(i+1)*h
        V=3*a*e+3*a*a*t*e*e
        R=F(2171,1000)*a**3*t*e**3+F(708,1000)*a**4*t*t*e**4
        cap=y+delta;d=1-cap/2
        if d<=0:return dict(status="BOUND_INCONCLUSIVE",step=i,trace=trace)
        q=V*V/(4*d)
        if h*q>=1:return dict(status="BOUND_INCONCLUSIVE",step=i,trace=trace)
        Y=ceilq((y+h*R)/(1-h*q))
        if Y>=cap:return dict(status="BOUND_INCONCLUSIVE",step=i,trace=trace)
        assert Y>=y and (Y-y)/h>=q*Y+R and cap<2
        e2=ceilq(e/(1+h))
        assert e2*(1+h)>=e
        trace.append(dict(step=i+1,exp_upper=str(e2),error_upper=str(Y),cap=str(cap)))
        maxcap=max(maxcap,cap);y=Y;e=e2
    t=steps*h
    x=3*a*e+F(2122,1000)*a*a*t*e*e+y
    return dict(status="STRICT_ENTRY" if x<2 else "BOUND_INCONCLUSIVE",
      a_over_nu=str(a),dimensionless_time=str(t),error_upper=str(y),maxcap=str(maxcap),
      Xminus_upper=str(x),Xminus_decimal=float(x),threshold="2",margin=str(2-x),trace=trace)

if __name__=="__main__":
    coefficients=fourier()
    rows=[envelope(a) for a in (F(1),F(21,20),F(107,100),F(27,25))]
    assert all(r["status"]=="STRICT_ENTRY" for r in rows)
    top=rows[-1]
    assert F(top["Xminus_upper"])<F(1651,1000)
    assert F(top["maxcap"])<F(148,100)
    # The upper envelopes use positive monotone powers of the amplitude;
    # the top-amplitude envelope also covers every 0<=a/nu<=27/25.
    report=dict(coefficients=coefficients,rows=rows,covered_amplitude_ratio="0 <= a/nu <= 27/25",
      scope="Unforced zero-mean cyclic 3D periodic data only; rational check of analytic full-space bridge.",
      universal_regularity="UNKNOWN",registered_nhc_certificate=False,novelty="NOT_ASSESSED")
    with open("ns_db03_exact.json","w") as f:json.dump(report,f,indent=2)
    print("NS_DB03_FOURIER",json.dumps(coefficients))
    for r in rows:print("NS_DB03_EXACT",json.dumps({k:v for k,v in r.items() if k!="trace"}))
