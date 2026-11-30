#!/usr/bin/env python3
"""Exact whole-fluid first and second enstrophy derivatives at initial data.
The full Fourier products are used; no Galerkin truncation."""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import product
from pathlib import Path
import json
from ns_global_system_01 import dot, cross, scale, add

ZERO=(Q(0),)*3
def make_b(modes):
    b={}
    for k,a in modes:
        assert dot(k,a)==0
        for s in (-1,1):
            b[scale(k,s)]=scale(a,Q(-s,2))
    return b

def wS(b):
    w={k:scale(cross(k,v),-1) for k,v in b.items()}
    S={k:tuple(tuple(-(k[j]*v[i]+k[i]*v[j])/2 for j in range(3)) for i in range(3)) for k,v in b.items()}
    return w,S

def tri(w,S,z):
    total=Q(0)
    for p,q in product(w,S):
        r=scale(add(p,q),-1)
        if r in z:
            total+=sum(w[p][i]*S[q][i][j]*z[r][j] for i,j in product(range(3),repeat=2))
    return total

def differential(b,nu):
    n=defaultdict(lambda:ZERO)
    for p,q in product(b,b):
        k=add(p,q)
        n[k]=add(n[k],scale(b[q],dot(b[p],q)))
    H={}
    nonlinear={}
    for k,v in n.items():
        if k==(0,0,0):
            assert v==ZERO
            continue
        p=dot(k,v)/dot(k,k)
        H[k]=tuple(tuple(-p*k[i]*k[j] for j in range(3)) for i in range(3))
        z=add(v,scale(k,-p))
        assert dot(k,z)==0
        if z!=ZERO:
            nonlinear[k]=z
    visc={k:scale(v,-nu*dot(k,k)) for k,v in b.items()}
    full={k:add(nonlinear.get(k,ZERO),visc.get(k,ZERO)) for k in nonlinear.keys()|visc.keys()}
    return full,nonlinear,visc,H

def rate(b,nu):
    w,S=wS(b)
    full,nonlinear,visc,H=differential(b,nu)
    wt,St=wS(full)
    wv,Sv=wS(visc)
    E=sum(dot(v,v) for v in b.values())/2
    Z=sum(dot(v,v) for v in w.values())/2
    D=sum(dot(k,k)*dot(v,v) for k,v in w.items())
    P=tri(w,S,w)
    Zt=P-nu*D
    assert sum(dot(v,wt.get(k,ZERO)) for k,v in w.items())==Zt
    Pt=tri(wt,S,w)+tri(w,St,w)+tri(w,S,wt)
    visc_Pt=tri(wv,S,w)+tri(w,Sv,w)+tri(w,S,wv)
    # S*w is a real Fourier field (even coefficients). Use Parseval.
    Sw=defaultdict(lambda:ZERO)
    for p,q in product(S,w):
        vec=tuple(dot(S[p][i],w[q]) for i in range(3))
        k=add(p,q)
        Sw[k]=add(Sw[k],vec)
    stretch_accel=sum(dot(v,v) for v in Sw.values())
    pressure_accel=-tri(w,H,w)
    assert Pt==stretch_accel+pressure_accel+visc_Pt, (Pt,stretch_accel,pressure_accel,visc_Pt)
    Dt=2*sum(dot(k,k)*dot(v,wt.get(k,ZERO)) for k,v in w.items())
    A=Pt-nu*Dt
    r=Zt/Z
    rt=A/Z-r*r
    return dict(E=E,Z=Z,P=P,D=D,Zt=Zt,Pt=Pt,Dt=Dt,
                stretching_acceleration=stretch_accel,pressure_acceleration=pressure_accel,
                viscous_P_acceleration=visc_Pt,combined_acceleration=A,
                log_growth=r,log_growth_derivative=rt,
                full_derivative_modes=len(full),initial_modes=len(b))

def audit():
    source=Path(__file__).with_name("DRNAS_IRS_08_STRAIN.json")
    modes=[(tuple(m["k"]),tuple(Q(x) for x in m["amplitude"])) for m in json.loads(source.read_text())["task"]["tasks"][0]["modes"]]
    rows=[]
    for mult,amp,nu in product((1,2,4),(Q(-1),Q(1),Q(3,4),Q(4,5),Q(1,256)),(Q(1),Q(1,16))):
        rows.append(dict(frequency=mult,amplitude=amp,nu=nu,
                         **rate(make_b([(scale(k,mult),scale(a,amp)) for k,a in modes]),nu)))
    shear=rate(make_b([((0,1,0),(Q(16),Q(0),Q(0)))]),Q(1))
    assert shear["log_growth"]==-2 and shear["log_growth_derivative"]==0
    assert shear["pressure_acceleration"]==0 and shear["stretching_acceleration"]==0
    return dict(status="EXACT_INITIAL_IDENTITIES",cases=len(rows)+1,rows=rows,shear=shear,
                global_regularity="UNKNOWN",registered_nhc_certificate=False,
                scope="Initial-time rational Fourier products and analytic identities only.")

if __name__=="__main__":
    print(json.dumps(audit(),default=str,sort_keys=True,indent=2))
