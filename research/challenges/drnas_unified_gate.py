#!/usr/bin/env python3
"""Research-only independent scalar replay. No native CORE or NS trajectory.
For nested layers V=sum b_i*1_{Omega_i}, volumes |Omega_i|=4*pi*r_i^3/3.
Analytic whole-space upper bound, plus non-certified radial eigenvalue diagnostics.
"""
from fractions import Fraction as F
import math, random, json
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
import numpy as np

QC=math.pi**2/4
# conservative rational lower bound on pi^2/4 (e.g. pi > 3.14159).
QC_LO=F(2467,1000)

def phi(q, qc=QC):
    d=max(0,q-qc)
    return min(d,d*d/4)

def bound(layers,nu=1, qc=QC):
    """Fixed layer decomposition, and optimization over full lower levels."""
    vals=[]
    for i in range(len(layers)+1):
        h=sum(b for b,r in layers[:i])
        tail=layers[i:]
        if not tail:
            vals.append(h);continue
        q=sum(b*r*r for b,r in tail)/nu
        peak=sum(b for b,r in tail)
        vals.append(h+peak*phi(q,qc)/q if q else h)
    return min(vals)

def square_eigen(q):
    if q<=QC:return 0.
    # Principal positive eigenvalue k^2, s in (pi/2,min(pi,sqrt(q))).
    lo=math.pi/2; hi=min(math.sqrt(q), math.pi-1e-10)
    def f(s):return s/math.tan(s)+math.sqrt(max(0,q-s*s))
    s=brentq(f,lo,hi,xtol=1e-14)
    return q-s*s

def radial_fd(layers,nu=1,N=4000,L=16):
    # Radial ground-state operator, Dirichlet at 0,L; r*f radial unknown.
    dx=L/(N+1); r=dx*np.arange(1,N+1)
    # Cell averaging avoids a first-order grid-boundary step bias, diagnostic only.
    pot=np.zeros(N)
    for b,R in layers:pot+=b*np.clip((R-r)/dx+0.5,0,1)
    diag=pot-2*nu/dx**2; off=np.full(N-1,nu/dx**2)
    return max(0.,float(eigh_tridiagonal(diag,off,select='i',select_range=(N-1,N-1),eigvals_only=True)[0]))

def main():
    rng=random.Random(218153)
    # Verify exact allocation identities, monotonic improvement vs coarse peak-radius bound,
    # and similarity scaling. All layers nested with decreasing radius.
    for _ in range(1200):
        n=rng.randrange(1,9);rs=sorted([F(rng.randrange(1,121),30) for _ in range(n)],reverse=True)
        bs=[F(rng.randrange(1,101),20) for _ in rs]; nu=F(rng.randrange(1,31),10)
        layers=list(zip(bs,rs));Q=sum(b*r*r for b,r in layers)/nu;peak=sum(bs)
        vis=[b*r*r/Q for b,r in layers]
        assert sum(vis)==nu
        assert all(b*r*r/v==Q for (b,r),v in zip(layers,vis))
        assert sum(v/r**2 for v,r in zip(vis,rs))==peak/Q
        a=bound(layers,nu,QC_LO); coarse=nu/rs[0]**2*phi(peak*rs[0]**2/nu,QC_LO)
        assert 0<=a<=coarse and a<=peak
        lam=F(rng.randrange(1,20),rng.randrange(1,20))
        scaled=[(b*lam**2,r/lam) for b,r in layers]
        assert bound(scaled,nu,QC_LO)==lam**2*a
    # Independent root solver diagnostics for the analytic spherical well.
    errs=[]; margins=[]
    for d in np.geomspace(1e-5,1000,400):
        q=QC+d; val=square_eigen(q); upper=phi(q)
        # cancellation at tiny d limits absolute accuracy
        assert val>=-1e-11 and val<=upper+1e-10
        errs.append(abs(val-upper));margins.append(upper-val)
    profiles=[[(1,1),(100,.05)],[(1,1),(100,.2)],[(2,1),(50,.1)],[(3,1)],[(5,1),(100,.1)],[(2,1),(3,.5),(200,.05)],[(2,1),(100,.03)],[(1,1),(1,.6),(1,.5)],[(8,1),(20,.25)],[(1,1),(1000,.03)]]
    rows=[]
    for Ls in profiles:
        peak=sum(b for b,r in Ls); r0=Ls[0][1];Q=sum(b*r*r for b,r in Ls)
        crude=1/r0**2*phi(peak*r0*r0); g=bound(Ls)
        e1=radial_fd(Ls,N=4000);e2=radial_fd(Ls,N=8000)
        # This is a diagnostic consistency check, not an outward certified PDE bound.
        assert e2<=g+0.015, (Ls,e2,g)
        rows.append(dict(layers=Ls,peak=peak,Q=Q,coarse=crude,layer_bound=g,fd_4000=e1,fd_8000=e2))
    # Exact negative control: U'=-2Z, Z=10000/sqrt(1-t), U=1+40000 sqrt(1-t),
    # scalar V=16/(1-t) on R=sqrt(1-t) so V^2 spatial integral=(1024*pi/3)/sqrt(1-t) < Z/3.
    # Use rational bound pi<22/7. Exact spectral lower via test supported in ball is (16-pi^2)/(1-t).
    assert F(1024,3)*F(22,7)<F(10000,3)
    assert 16-F(22,7)**2>F(1,4) # Z'/2Z=1/(4*(1-t))
    # Scalar histories not a velocity field. finite energy use 40000; diverging log integral.
    # Exact switching controls: each separate sum diverges, min sum <= 4 on s increments 2^-j.
    for n in range(1,257):
        a=[(F(j+1),F(2**j)) if j%2==0 else (F(2**j),F(j+1)) for j in range(n)]
        m=sum(min(x,y)*F(1,2**j) for j,(x,y) in enumerate(a))
        assert m<4 and sum(x*F(1,2**j) for j,(x,y) in enumerate(a))>=n//2
        assert sum(y*F(1,2**j) for j,(x,y) in enumerate(a))>=n//2
    result=dict(scope='ARITHMETIC_AND_SCALAR_OPERATOR_ONLY',rational_fixtures=1200,square_well_root_fixtures=400,radial_profiles=10,radial_eigensolves=20,exact_switching_prefixes=256,rows=rows,scalar_negative_control='PASS',native_CORE='NOT_RUN',continuous_R3_trajectory='NOT_COMPUTED',universal_regularity='UNKNOWN')
    print(json.dumps(result,indent=2));return result
if __name__=='__main__':main()
