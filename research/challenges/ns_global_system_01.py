#!/usr/bin/env python3
"""Exact initial-time global Fourier balances + analytic obstruction.
No finite Fourier audit is a global solution of the PDE.
The whole-fluid split retains every strain contribution of the input.
"""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import product
from pathlib import Path
import hashlib
import json
from ns_r3_01 import audit as localization

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def scale(a,s):
    return tuple(s*x for x in a)

def balance(modes,nu):
    # u_hat=i*b, with b real and odd, for sine input.
    b={}
    for k,a in modes:
        assert k!=(0,0,0) and dot(k,a)==0
        for sign in (-1,1):
            key=scale(k,sign)
            assert key not in b
            b[key]=scale(a,Q(-sign,2))
    w={k:scale(cross(k,v),-1) for k,v in b.items()}
    S={k:tuple(tuple(-(k[j]*v[i]+k[i]*v[j])/2 for j in range(3))
        for i in range(3)) for k,v in b.items()}
    E=sum(dot(v,v) for v in b.values())/2
    Z=sum(dot(v,v) for v in w.values())/2
    D0=sum(dot(k,k)*dot(v,v) for k,v in w.items())
    Pq={k:Q(0) for k in S}
    for p,q in product(w,S):
        r=scale(add(p,q),-1)
        if r in w:
            Pq[q]+=sum(w[p][i]*S[q][i][j]*w[r][j]
                      for i,j in product(range(3),repeat=2))
    P=sum(Pq.values())
    # Independent derivation: quadratic convection, full untruncated convolution,
    # pressure Poisson solve via Leray projection. Pressure is not a free input.
    n=defaultdict(lambda:(Q(0),)*3)
    for p,q in product(b,b):
        k=add(p,q)
        n[k]=add(n[k],scale(b[q],dot(b[p],q)))
    projected={}
    for k,v in n.items():
        if k==(0,0,0):
            assert v==(0,0,0)
            continue
        pressure=dot(k,v)/dot(k,k)
        projected[k]=add(v,scale(k,-pressure))
        assert dot(k,projected[k])==0
    T={k:dot(v,projected.get(k,(Q(0),)*3)) for k,v in b.items()}
    assert sum(T.values())==0
    assert sum(dot(k,k)*v for k,v in T.items())==P
    assert sum(dot(k,k)*dot(v,v) for k,v in b.items())==2*Z
    maxK=max(max(map(abs,k)) for k in b)
    splits=[]
    for K in range(maxK+1):
        L=sum(v for k,v in Pq.items() if max(map(abs,k))<=K)
        H=P-L
        CK2=Q((2*K+1)**3*K*(K+1))
        if L>0:
            assert L**2<=8*E*Z**2*CK2
        reserve=nu*D0-H
        # The remainder is signed, not the sum of absolute transfer magnitudes.
        splits.append(dict(K=K,low=L,high=H,reserve=reserve,
                           C_K_squared=CK2,closes_instantaneous=reserve>=0))
    minK=next(x["K"] for x in splits if x["closes_instantaneous"])
    return dict(energy=E,enstrophy=Z,stretching=P,dissipation=nu*D0,
                enstrophy_rate=P-nu*D0,energy_rate=-2*nu*Z,
                nonlinear_energy_transfer=sum(T.values()),
                pressure_projected_modes=len(projected),minimum_instantaneous_cutoff=minK,
                splits=splits)

def audit():
    source=Path(__file__).with_name("DRNAS_IRS_08_STRAIN.json")
    raw=source.read_bytes()
    task=json.loads(raw)["task"]["tasks"][0]
    modes=[(tuple(m["k"]),tuple(Q(x) for x in m["amplitude"])) for m in task["modes"]]
    assert all(m["wave"]=="sin" for m in task["modes"])
    rows=[]
    # Deterministic phase, amplitude, viscosity, and frequency controls.
    for mult,amp,nu in product((1,2,4,8),(Q(-1),Q(1),Q(1,16)),(Q(1),Q(1,16))):
        res=balance([(scale(k,mult),scale(a,amp)) for k,a in modes],nu)
        rows.append(dict(frequency_multiplier=mult,amplitude=amp,viscosity=nu,**res))
    original=balance(modes,Q(1))
    assert (original["energy"],original["enstrophy"],original["stretching"],
            original["dissipation"],original["enstrophy_rate"])==(
            Q(769,4),Q(1025,4),Q(1024),Q(1537,2),Q(511,2))
    opposite=balance([(k,scale(a,-1)) for k,a in modes],Q(1))
    assert opposite["stretching"]==-original["stretching"]
    assert opposite["energy"]==original["energy"] and opposite["enstrophy"]==original["enstrophy"]
    shear=balance([((0,1,0),(Q(16),Q(0),Q(0)))],Q(1))
    assert shear["stretching"]==0 and shear["minimum_instantaneous_cutoff"]==0
    local=localization()
    assert local["rows"][0]["initial_enstrophy_rate_sign"]=="POSITIVE"
    # Localized smooth solenoidal witness has P>0. On R3,
    # v_lambda=lambda^(3/2)*v(lambda*x), so E stays fixed,
    # Z scales lambda^2, P lambda^(9/2), nu D0 lambda^4.
    # Divide Z'<=a(E,nu)Z+b(E,nu)Z^2 by Z^2.
    # The left tends to +infinity, the right tends to b.
    # The compact support can be embedded in a fixed periodic cell for large lambda;
    # it is mean-zero because it is a compactly supported curl.
    exps=local["fixed_energy_scaling_exponents"]
    assert Q(exps["stretching"])-2*Q(exps["enstrophy"])==Q(1,2)
    assert Q(exps["dissipation"])-2*Q(exps["enstrophy"])==0
    return dict(schema="DRNAS_NS_GLOBAL_SYSTEM_01",source_sha256=hashlib.sha256(raw).hexdigest(),
                exact_initial_cases=len(rows)+1,original=original,phase_reversed=opposite,
                shear_control=shear,rows=rows,localization=local,
                energy_only_quadratic_rate_bound="REFUTED_BY_FIXED_ENERGY_CONCENTRATION",
                split_identity="P=P_low+P_high; Z'=P-nu*D0",
                continuation="CONDITIONAL: integral of C_K(t) and positive_reserve_deficit/Z finite",
                global_regularity="UNKNOWN",registered_nhc_certificate=False,
                scope="Exact initial-time algebra and analytic scaling construction; no dynamic or universal regularity claim.")

if __name__=="__main__":
    print(json.dumps(audit(),default=str,sort_keys=True,indent=2))
