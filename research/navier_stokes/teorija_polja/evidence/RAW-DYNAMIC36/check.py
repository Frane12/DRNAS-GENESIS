"""Exact rational bounds for RAW-DYNAMIC36. All Fourier modes of initial RHS retained."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json
from pathlib import Path
import sympy as sp
K=F(2); H=F(36,5); rho=F(1,16); nu0=F(11,1000); nu=F(2,125); eps=F(1,16)
I=sp.I

def clip(x): return max(F(0),min(F(1),x))
def V(r2):
    x=F(r2)/K**2
    return clip((x-1)/3)-rho*clip((4*x-1)/3)
def L(r2): return 1-rho-V(r2)
def R(r2): return (F(r2)-F(19,16)*K**2)*V(r2)
def sqrt_up(x,scale=10**9):
    x=F(x); assert x>=0
    if x==0:return F(0)
    a=isqrt(x.numerator*scale**2//x.denominator)
    y=F(a,scale)
    if y*y<x:y+=F(1,scale)
    assert y*y>=x
    return y

def exp_up(x, n=16):
    x=F(x); assert 0<=x<n+2
    term=F(1); total=term
    for k in range(1,n+1):
        term*=x/k; total+=term
    return total+term*x/(n+1)/(1-x/(n+2))

def psd_base():
    # Revalidate prior untruncated base certificate at nu0 with Lcut=12.
    cutoff=12; at=nu0*(1-rho)*(cutoff**2-F(19,16)*K**2)-F(1,2)
    assert at>0
    penalty=F(1,4)/at; n=0; minp=None
    for ky,kz in product(range(1-cutoff,cutoff),repeat=2):
      prev=None; was_high=False
      for kx in range(1-cutoff,cutoff):
        r2=kx*kx+ky*ky+kz*kz
        if not ((H-2*K)**2<=r2<cutoff**2):prev=None;was_high=False;continue
        high=r2>=H**2; d=nu0*R(r2)
        if high and r2>=(cutoff-1)**2:d-=penalty
        p=d-F(1,16)/prev if prev is not None and (high or was_high) else d
        assert p>0
        n+=1; minp=p if minp is None else min(minp,p)
        prev=p;was_high=high
    assert n==6976
    return n,minp,at

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def norm2(a):return F(sp.simplify(sum(sp.conjugate(x)*x for x in a)))
def paired(m,k,a,sine=False):
    m[k]=tuple(sp.Rational(v)*(-I/2 if sine else sp.Rational(1,2)) for v in a)
    m[tuple(-x for x in k)]=tuple(sp.conjugate(x) for x in m[k])
def field(A):
    m={}
    paired(m,(1,0,0),(0,F(16,15),0),True)
    paired(m,(0,1,0),(0,0,F(1,15)),True)
    paired(m,(0,0,1),(F(1,15),0,0),True)
    paired(m,(5,5,1),(5*A,-5*A,0))
    paired(m,(6,5,1),(5*A,-6*A,0))
    return {k:v for k,v in m.items() if norm2(v)>0}
def rhs(m):
    out={}
    for p,a in m.items():
      for q,b in m.items():
        k=add(p,q); z=-I*dot(a,q)
        if z!=0:out[k]=add(out.get(k,(0,0,0)),tuple(z*v for v in b))
    N={}
    for k,n in out.items():
        r2=dot(k,k)
        if r2==0:assert norm2(n)==0;continue
        v=tuple(sp.expand(x-dot(k,n)*j/r2) for x,j in zip(n,k))
        assert sp.expand(dot(k,v))==0
        if norm2(v):N[k]=v
    return N

def main():
    n,minp,at=psd_base()
    rmin=R((H-2*K)**2); rnear=R((H-1)**2)
    margin=min(nu*rmin,(nu-nu0)*rnear-2*eps)
    assert margin==F(2107,64000)
    # Universal strain perturbation block bound phi<5/3.
    phi=F(5,3); assert phi*phi-phi-1>0
    # Exact lattice sum for filter, full low support allowed to evolve (not q0=1).
    C=sum(F(dot(k,k))*L(dot(k,k)) for k in product(range(-3,4),repeat=3) if 0<dot(k,k)<16)
    assert C==F(7837,8)
    rows=[]
    for A in [F(1),F(1,2),F(1,4),F(1,10)]:
        m=field(A); N=rhs(m)
        E=sum(norm2(v) for v in m.values())/2
        assert sum(sp.expand(dot(tuple(sp.conjugate(v) for v in m[k]),N.get(k,(0,0,0)))) for k in m)==0
        U=sqrt_up(2*E)
        # Stationary-reference residual f0=N(u0)+nu Delta u0, ALL generated modes.
        residual={k:tuple(sp.expand(x-sp.Rational(nu)*dot(k,k)*y) for x,y in zip(N.get(k,(0,0,0)),m.get(k,(0,0,0)))) for k in set(N)|set(m)}
        F0=sqrt_up(sum(norm2(v) for v in residual.values()))
        # Full strain of u0 bounded by sum of singular norms of Fourier coefficient matrices.
        strain=sum(sqrt_up(F(dot(k,k))*norm2(v))/2 for k,v in m.items())
        B0=sum(L(dot(k,k))*sqrt_up(F(dot(k,k))*norm2(v))/2 for k,v in N.items() if 0<dot(k,k)<16)
        # For s<=t, strain*t<1: ||u(s)-u0||<=F0*s/(1-strain*t).
        # Then ||S(t)-heat(S0)||<=B0*t+ C*U*F0*t^2/[4(1-strain*t)].
        A2=C*U*F0/4
        sigma0=F(1,10)
        analytic0=sum(sqrt_up(norm2(v))*exp_up(sigma0*sum(abs(x) for x in k)) for k,v in m.items())
        slope=analytic0.numerator//analytic0.denominator+1
        assert slope>analytic0
        T_exist=sigma0/(2*slope) # radius>=.05 with sigma'=-slope
        # Largest certified integer microsecond endpoint (grid selection, not exact best time).
        ok=lambda t: t<=T_exist and strain*t<1 and phi*(B0*t+A2*t*t/(1-strain*t))<margin
        lo=0;hi=int(T_exist*10**6)+1
        while hi-lo>1:
            mid=(hi+lo)//2
            if ok(F(mid,10**6)):lo=mid
            else:hi=mid
        t=F(lo,10**6); assert ok(t) and not ok(F(lo+1,10**6))
        # Energy-only bound independent of reference residual.
        t_energy=margin/(phi*E*C/2)
        gap=margin-phi*(B0*t+A2*t*t/(1-strain*t))
        rows.append(dict(A=str(A),E=str(E),U_upper=str(U),F0_upper=str(F0),strain_upper=str(strain),B0_upper=str(B0),A2_upper=str(A2),rhs_modes=len(N),analytic_slope=slope,T_exist=str(T_exist),T_energy=float(t_energy),T_cert=str(t),T_cert_decimal=float(t),remaining_gap=str(gap),remaining_gap_decimal=float(gap),improvement=float(t/t_energy)))
    result=dict(pivots=n,min_pivot=str(minp),outer_margin=str(at),initial_margin=str(margin),filter_sum=str(C),rows=rows)
    print(json.dumps(result,indent=2));Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
