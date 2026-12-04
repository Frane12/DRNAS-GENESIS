#!/usr/bin/env python3
"""R^3 localization audit of the unresolved IRS-08 datum.

Analytic construction: let R=2*pi*N and K be the convolution of three
unit-width normalized box kernels and a nonnegative C-infinity mollifier
of mass one, each supported on [-1/2,1/2]. Put
h_R=1_{[-R-2,R+2]}*K and chi=product_i h_R(x_i).
Then chi=1 on [-R,R]^3, chi=0 outside [-R-4,R+4]^3,
0<=chi<=1, and |D^alpha chi|<=2^|alpha| for |alpha|<=3:
differentiate distinct boxes as signed measures of total variation 2.
For U=sum a sin(k.x), k.a=0, use
A=sum (k cross a)/|k|^2 cos(k.x), curl A=U.
u_lambda=lambda curl(chi A) is smooth, compactly supported, solenoidal.
It equals lambda U on the inner cube. That cube contains integer periods.

For E=||curl u||_2^2/2 and nu=1, the instantaneous NS identity is
E'=integral omega^T S omega - integral |grad omega|^2.
We calculate its inner-cube volume average exactly by Fourier convolution.
The outer shell is bounded by uniform derivative estimates, not by grid
quadrature. This is a proof of an initial-time sign, not a time trajectory.
The analytic smooth cutoff construction and inequalities require review;
the rational arithmetic is independently replayable. No R3 NHC claim.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import hashlib
import json

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))

def audit():
    source=Path(__file__).with_name("DRNAS_IRS_08_STRAIN.json")
    raw=source.read_bytes()
    task=json.loads(raw)["task"]["tasks"][0]
    assert task["viscosity"]==1
    modes=[(tuple(m["k"]),tuple(Q(x) for x in m["amplitude"])) for m in task["modes"]]
    assert all(m["wave"]=="sin" for m in task["modes"])
    assert all(dot(k,a)==0 and 0<max(map(abs,k))<=1 for k,a in modes)
    # Fourier velocity coefficient i*b. Vorticity and strain coefficients real.
    b={tuple(s*x for x in k):tuple(-s*x/2 for x in a)
       for k,a in modes for s in (-1,1)}
    assert len(b)==2*len(modes)
    w={k:tuple(-x for x in cross(k,v)) for k,v in b.items()}
    strain={k:tuple(tuple(-(k[j]*v[i]+k[i]*v[j])/2 for j in range(3))
                    for i in range(3)) for k,v in b.items()}
    stretching=Q(0)
    for p,q in product(w,strain):
        r=tuple(-x-y for x,y in zip(p,q))
        if r in w:
            stretching+=sum(w[p][i]*strain[q][i][j]*w[r][j]
                            for i,j in product(range(3),repeat=2))
    diss=sum(dot(k,k)*dot(v,v) for k,v in w.items())
    half_enstrophy=sum(dot(v,v) for v in w.values())/2
    kinetic=sum(dot(v,v) for v in b.values())/2
    assert (kinetic,half_enstrophy,stretching,diss)==(Q(769,4),Q(1025,4),Q(1024),Q(1537,2))
    # Check exact Fourier curl potential for each input mode.
    potential=[(k,tuple(x/dot(k,k) for x in cross(k,a))) for k,a in modes]
    assert all(tuple(-x for x in cross(k,c))==a for (k,c),(_,a) in zip(potential,modes))
    M=max(sum(abs(c[i]) for k,c in potential) for i in range(3))
    assert M==25
    # Every partial derivative of order m<=2 of each u component <=
    # 2*M*3^(m+1): Leibniz, |D^alpha chi|<=2^|alpha|, |D^beta A_i|<=M.
    u0,u1,u2=(2*M*3**(m+1) for m in range(3))
    # |omega_i|<=2*u1, |S_ij|<=u1, |partial_j omega_i|<=2*u2.
    stretch_density=9*(2*u1)**2*u1
    diss_density=9*(2*u2)**2
    N=200_000_000
    # For R>=4, shell volume / inner volume =
    # (1+4/R)^3-1 <= 28/R < 28/(6*N), since pi>3.
    ratio=Q(28,6*N)
    rows=[]
    for lam in (Q(1),Q(-1),Q(1,2),Q(2)):
        interior=lam**3*stretching-lam**2*diss
        error=ratio*(abs(lam)**3*stretch_density+lam**2*diss_density)
        low,high=interior-error,interior+error
        sign="POSITIVE" if low>0 else "NEGATIVE" if high<0 else "UNKNOWN"
        rows.append({"amplitude":str(lam),"interior_rate_density":str(interior),
                     "shell_error_bound":str(error),"rate_per_inner_volume_interval":[str(low),str(high)],
                     "initial_enstrophy_rate_sign":sign})
    assert [r["initial_enstrophy_rate_sign"] for r in rows]==["POSITIVE","NEGATIVE","NEGATIVE","POSITIVE"]
    # Positive integrated stretching follows from positive net rate and diss>=0.
    # Fixed-energy scaling u_L=L^(3/2)*u(L*x) gives kinetic energy invariant,
    # stretching exponent 9/2, dissipation exponent 4, enstrophy exponent 2.
    # Thus E'/E unbounded at fixed kinetic energy as L->infinity.
    a=Q(3,2)
    scaling={"kinetic":2*a-3,"stretching":3*a+3-3,"dissipation":2*a+4-3,"enstrophy":2*a+2-3}
    assert scaling=={"kinetic":0,"stretching":Q(9,2),"dissipation":4,"enstrophy":2}
    assert scaling["stretching"]>scaling["dissipation"]
    energy_upper=Q(3,2)*u0**2*(1+ratio)
    return {"schema":"DRNAS_NS_R3_01","source_sha256":hashlib.sha256(raw).hexdigest(),
            "domain":"R^3","viscosity":"1","N":N,"support_halfwidth":"2*pi*N+4",
            "field":"lambda curl(chi_R A)","smooth_compact_solenoidal":"ANALYTIC_CONSTRUCTION",
            "kinetic_energy_per_inner_volume_upper_at_lambda_1":str(energy_upper),
            "periodic_control":{"kinetic":str(kinetic),"half_enstrophy":str(half_enstrophy),
              "stretching":str(stretching),"dissipation":str(diss),"half_enstrophy_rate":str(stretching-diss),
              "core_full_enstrophy_rate":str(2*(stretching-diss))},
            "bounds":{"A_component":str(M),"u_component_derivative_order_0_1_2":[str(u0),str(u1),str(u2)],
                "shell_volume_ratio_upper":str(ratio),"stretch_density_upper":str(stretch_density),"diss_density_upper":str(diss_density)},
            "rows":rows,"fixed_energy_scaling_exponents":{k:str(v) for k,v in scaling.items()},
            "instantaneous_monotone_enstrophy":"REFUTED_BY_LOCALIZED_CONSTRUCTION",
            "linear_enstrophy_growth_coefficient_from_kinetic_energy_alone":"REFUTED_BY_SCALING",
            "global_regularity":"UNKNOWN","physical_validation":False,
            "scope":"Exact rational arithmetic and explicit analytic initial-data construction; no evolution simulation, no universal R3 continuation certificate; very conservative support radius."}

if __name__=="__main__":
    print("DRNAS_NS_R3_01 "+json.dumps(audit(),sort_keys=True),flush=True)
