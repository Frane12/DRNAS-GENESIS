#!/usr/bin/env python3
"""Conditional whole-space HY spectral tail bound; no universal proof admission."""
from fractions import Fraction as F
from math import isqrt, factorial
from pathlib import Path
import hashlib, json
from ns_osgood_spectral_tail02 import cutoff, lower_L

PARENT_SHA256="6277b203b4250e0bd658ba90c029f4fc345fe95bc5a5854f47c9a7d4910f7969"
C=F(1,10)  # safe upper for 1/(4 sqrt(2 pi)), since pi>25/8
THETA=tuple(F(i,16) for i in range(1,17))
SCALE=10**18

def require(ok, message):
    if not ok:
        raise ValueError(message)

def kap(nu):
    return F(4096,27)*nu**4/C**4

def high_raw(nu,k,h):
    """Upper bound for (P_high-high-high - 2 nu Q_high)/(2 nu).
    h bounds the ENTIRE high strain L2 squared norm, not a grid tail.
    Q_high >= k^2 H. For each theta the cubic in H is convex on [0,h].
    """
    require(nu>0 and k>0 and h>=0,"physical domain")
    if k>=h/(400*nu**2):
        return F(0)
    return min(max(F(0), h**3/(kap(nu)*t**3)-(1-t)*k*k*h) for t in THETA)

def clock_rate(nu,e0,e,z,h):
    """Conditional upper bound in normalized energy clock, instantaneous.
    e,z,h are upper E, lower Z, upper H, respectively; e0 exact initial E.
    The cutoff and bounds must belong to the same R3 solution.
    """
    nu,e0,e,z,h=map(F,(nu,e0,e,z,h))
    require(h>=0,"tail norm")
    k,_,_,zs,L=cutoff(nu,e0,e,z)
    fraction=min(F(1),h/z) if z else F(1)
    # |mixed| <= 4/sqrt(6) ||S_lo||inf (Z+2H)/3.
    # After changing clocks the coefficient is (1+2H/Z)/(9*pi).
    low=(1+2*fraction)/27
    raw=high_raw(nu,k,h)
    # H<=Z gives a second valid bound, also at Z_lower=0.
    high=e0*h*h/(kap(nu)*(z+zs)*L)
    if z:
        high=min(high,e0*raw/(z*(z+zs)*L))
    elif not raw:
        high=F(0)
    old=16*h*h/(zs*(z+zs)*L)
    assert 0<=high<=old/20_000_000
    assert 0<=low<=F(1,9)<F(1,7)
    return k,low,high,old

def ledger(nu,e0,slabs):
    require(bool(slabs),"empty ledger")
    s=F(0); total=F(0)
    for row in slabs:
        require(row["domain"]=="R3" and row["tail_kind"]=="FULL_COMPLEMENT_STRAIN_L2_SQUARED","scope")
        a,b,e,z,h,k=map(F,(row["s0"],row["s1"],row["E_upper"],row["Z_lower"],row["H_upper"],row["K"]))
        require(a==s and a<b<=1,"clock gap/reset/overlap")
        require(e>=F(e0)*(1-a),"energy upper inconsistent with clock")
        kk,l,r,_=clock_rate(nu,e0,e,z,h)
        require(k==kk,"cutoff mismatch")
        total+=(b-a)*(l+r); s=b
    return dict(bound=str(total),s_end=str(s),scope="CONDITIONAL_ARITHMETIC",
                actual_continuous_source_replay="NOT_RUN",universal_regularity="UNKNOWN")

def down(x):
    return F(x.numerator*SCALE//x.denominator,SCALE)

def up(x):
    return -down(-x)

def sqrt_bounds(x):
    y=F(isqrt(x.numerator*SCALE*SCALE//x.denominator),SCALE)
    return y,y+F(1,SCALE)

def atan_bracket(q,n):
    x=sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n)),F(0))
    y=x+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(x,y),max(x,y)

def exp_bounds(x):
    require(x>=0,"exponential argument")
    n=0
    while x>F(1,2):
        x/=2; n+=1
    lo=down(sum(((-x)**j/F(factorial(j)) for j in range(12)),F(0)))
    hi=up(sum(((-x)**j/F(factorial(j)) for j in range(13)),F(0)))
    for _ in range(n):
        lo=down(lo*lo); hi=up(hi*hi)
    return max(F(0),lo),min(F(1),hi)

# Source: DRNAS_R3_teorem_regularnosti.pdf, equations (7)-(8) and h(r).
# For the Gaussian curl family, normalize amplitude to any exact E0.
# Z/E=247/31; after fixed-energy concentration u_q=q^3 u(q^2 x),
# Z/E=(247/31) q^4 and the radial enstrophy cutoff is k/q^2.
WEIGHTS=((F(1,3),6),(F(2,15),8),(F(19,420),10))

def mass(a,b):
    return sum((c*(b**(n+1)-a**(n+1))/(n+1) for c,n in WEIGHTS),F(0))

def gaussian_tail_fraction(R):
    al,ah=atan_bracket(5,20);bl,bh=atan_bracket(239,8)
    pi0=16*al-4*bh;pi1=16*ah-4*bl
    assert pi0>F(25,8)
    # Gaussian even half-line moments; exact recurrence at variance 1.
    def odd_df(n):
        r=1
        for j in range(1,n+1,2): r*=j
        return r
    coeff=sum((c*odd_df(n-1) for c,n in WEIGHTS),F(0))
    assert coeff==F(247,4)
    t0=coeff*sqrt_bounds(pi0/2)[0]
    t1=coeff*sqrt_bounds(pi1/2)[1]
    end=min(R,F(12)); lo=hi=F(0)
    for i in range(96):
        a=end*i/96;b=end*(i+1)/96
        m=mass(a,b)
        lo+=m*exp_bounds(b*b/2)[0]
        hi+=m*exp_bounds(a*a/2)[1]
    hl=max(F(0),1-hi/t0) if R<=12 else F(0)
    hu=min(F(1),1-lo/t1)
    assert 0<=hl<=hu<=1
    return hl,hu

def selftest():
    parent=Path(__file__).with_name("ns_osgood_spectral_tail02.py")
    assert hashlib.sha256(parent.read_bytes()).hexdigest()==PARENT_SHA256
    young=0
    for nu in (F(1,4),F(1),F(4)):
        for h in (F(1,4),F(1),F(2),F(8)):
            H=h**4
            for q in (F(1,8),F(1),F(4),F(16)):
                Q=q**4
                for theta in THETA:
                    assert C*h**3*q**3-2*nu*theta*Q<=2*nu*H**3/(kap(nu)*theta**3)
                    young+=1
                for k in (F(1,16),F(1),F(16)):
                    if Q>=k*k*H:
                        for Hup in (H,H*2):
                            assert C*h**3*q**3-2*nu*Q<=2*nu*high_raw(nu,k,Hup)
    rows=[]
    for e0 in map(F,(1,16,256,4096)):
        for q in map(F,(1,2,4,8,16,32,64)):
            z=F(247,31)*e0*q**4
            k,*_=cutoff(1,e0,e0,z)
            h0,h1=gaussian_tail_fraction(k/q**2)
            kk,low,new,old=clock_rate(1,e0,e0,z,z*h1)
            assert kk==k
            rows.append(dict(E0=str(e0),concentration=str(q),Z=str(z),cutoff=str(k),
                H_over_Z_lower=float(h0),H_over_Z_upper=float(h1),
                high_clock_upper=float(new),old_clock_upper=float(old),
                absorption_gate=bool(k>=z*h1/400)))
    # Concentration remains an obstruction to an energy-only pointwise cap.
    for e0 in ("1","16","256","4096"):
        assert next(r for r in rows if r["E0"]==e0 and r["concentration"]=="64")["H_over_Z_lower"]>0.9
    k,*_=cutoff(1,1,1,1)
    row=dict(domain="R3",tail_kind="FULL_COMPLEMENT_STRAIN_L2_SQUARED",s0="0",s1="1/4",
             E_upper="1",Z_lower="1",H_upper="1/4",K=str(k))
    result=ledger(1,1,[row])
    for lam in (F(1,8),F(1,2),F(2),F(16)):
        scaled=dict(row,E_upper=str(1/lam),Z_lower=str(lam),H_upper=str(lam/4),K=str(k*lam))
        assert ledger(1,1/lam,[scaled])["bound"]==result["bound"]
    bad=0
    for key,value in (("domain","T3"),("tail_kind","FINITE_GRID"),("s0","1/8"),
            ("s1","5/4"),("H_upper","-1"),("K",str(k*2)),("E_upper","1/2")):
        try: ledger(1,1,[dict(row,**{key:value})])
        except ValueError: bad+=1
        else: raise AssertionError(("accepted invalid fixture",key))
    for r in rows: print("HY_TAIL03_R3_INITIAL",json.dumps(r,sort_keys=True))
    print("HY_TAIL03_RESULT",json.dumps(dict(status="PASS",young_fixtures=young,
        actual_R3_initial_spectra=len(rows),absorption_initial_gates=sum(r["absorption_gate"] for r in rows),
        negative_controls_rejected=bad,dilation_controls=4,parent_sha256=PARENT_SHA256,
        scope="R3_INITIAL_SPECTRA_AND_CONDITIONAL_ARITHMETIC_ONLY",
        full_temporal_tail="UNKNOWN",native_new_experiment="NOT_RUN",universal_regularity="UNKNOWN")))

if __name__=="__main__":
    selftest()
