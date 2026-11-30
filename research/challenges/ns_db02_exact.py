#!/usr/bin/env python3
"""Exact arithmetic checks for the analytical NS-DB02 bounds.
No simulation, no automatic theorem-prover certificate, no universal claim.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import json

ZERO=(F(0),)*3
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def check_real_solenoidal(b):
    for k,c in b.items():
        assert any(k) and dot(k,c)==0
        assert b[tuple(-x for x in k)]==tuple(-x for x in c)

def nonlinear(b):
    # uhat=i*b, B=-P(u.grad u), Bhat=i*n.
    n=defaultdict(lambda:[F(0)]*3)
    for p,a in b.items():
        for q,c in b.items():
            k=tuple(x+y for x,y in zip(p,q))
            for j in range(3): n[k][j]+=dot(a,q)*c[j]
    out={}
    for k,c in n.items():
        if not any(k):
            assert not any(c)
            continue
        d=dot(k,c)/dot(k,k)
        w=tuple(x-d*y for x,y in zip(c,k))
        if any(w): out[k]=w
    check_real_solenoidal(out)
    return out

def tg():
    a=F(2,5);nu=F(1,5)
    b={(i,j,k):(-a*i/8,a*j/8,F(0)) for i,j,k in product((-1,1),repeat=3)}
    check_real_solenoidal(b)
    squared={dot(c,c)/dot(k,k) for k,c in b.items()}
    assert len(squared)==1
    x_squared=len(b)**2*squared.pop()
    assert x_squared==F(8,75)<(2*nu)**2
    return dict(case="DB04 Taylor-Green",Xminus_squared=str(x_squared),
        threshold_squared=str((2*nu)**2),strict_margin_squared=str((2*nu)**2-x_squared),
        conclusion="Analytic small-data criterion applies at t=0")

def cyclic():
    a=F(3,20);nu=F(1,5);b={}
    for j,k in enumerate(((0,0,1),(1,0,0),(0,1,0))):
        for s in (-1,1):
            v=list(ZERO);v[j]=-s*a/2
            b[tuple(s*x for x in k)]=tuple(v)
    check_real_solenoidal(b)
    assert all(dot(k,k)==1 and dot(c,c)==(a/2)**2 for k,c in b.items())
    n=nonlinear(b)
    assert len(n)==12
    assert all(dot(k,k)==2 and dot(c,c)==(a*a/4)**2 for k,c in n.items())
    r_squared=F(len(n)**2)*((a*a/4)**2)/2
    assert r_squared==9*a**4/2
    assert F(71,100)**2>F(1,2)
    # Exact rational upper envelopes for 200 time intervals.
    D=10**9
    def ceilq(x): return F(-((-x.numerator*D)//x.denominator),D)
    v=3*a;y=F(0);dt=F(1,100);cap=F(1,10);d=nu-cap/2
    assert d==F(3,20) and v>2*nu
    trace=[]
    for i in range(200):
        q=v*v/(4*d);r=F(71,300)*v*v
        assert dt*q<1
        Y=ceilq((y+dt*r)/(1-dt*q))
        assert Y>=y and Y<cap
        assert (Y-y)/dt>=q*Y+r
        V=ceilq(v/(1+nu*dt))
        assert V*(1+nu*dt)>=v
        trace.append(dict(step=i+1,V_left=str(v),V_right=str(V),error_upper=str(Y)))
        y,v=Y,V
    assert y==F(84358176,10**9) and v==F(301764627,10**9)
    assert v+y==F(386122803,10**9)<2*nu
    return dict(case="DB03 cyclic",initial_Xminus=str(3*a),residual_initial_squared=str(r_squared),
        t=str(200*dt),heat_upper=str(v),error_upper=str(y),Xminus_upper=str(v+y),
        threshold=str(2*nu),strict_margin=str(2*nu-v-y),
        conclusion="Analytic full-space error barrier reaches small-data region",trace=trace)

if __name__=="__main__":
    report=dict(cases=[tg(),cyclic()],scope="Specified smooth unforced mean-zero data on 2pi torus; analytic proofs in companion note; arithmetic checked exactly.",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False,novelty="NOT_ASSESSED")
    with open("ns_db02_exact.json","w") as f: json.dump(report,f,indent=2)
    for c in report["cases"]:
        print("NS_DB02_EXACT",json.dumps({k:v for k,v in c.items() if k!="trace"}))
