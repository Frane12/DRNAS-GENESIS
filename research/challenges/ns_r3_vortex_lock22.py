"""LOCK22: exact radial quantile identities and terminal-atom clock controls.
Not an NS time integrator or an independent proof checker.
"""
import json
from fractions import Fraction as F
from random import Random
import sympy as s

r = s.symbols('r', positive=True)
x = r-1
chi = 1-10*x**3+15*x**4-6*x**5
for b,val in [(1,1),(2,0)]:
    assert chi.subs(r,b)==val
    for n in (1,2):
        assert s.diff(chi,r,n).subs(r,b)==0
assert s.factor(s.diff(chi,r)) == -30*(r-1)**2*(r-2)**2

def integ(p,a,b):
    return sum(v*(s.Integer(b)**(k+1)-s.Integer(a)**(k+1))/(k+1)
               for (k,),v in s.Poly(s.expand(s.cancel(p)),r).terms())

def weighted(p):
    return integ(p,0,1)+integ(chi*p,1,2)

rows=[]
for k in range(4,10):
    f=(1-r*r/9)**k
    fp=s.diff(f,r); fpp=s.diff(fp,r)
    # All energies, fluxes and derivatives in this loop are divided by pi.
    E=s.Rational(4,3)*weighted(r**4*f**2)
    K=-s.Rational(4,3)*integ(s.diff(chi,r)*r**5*f**2,1,2)
    assert E>0 and K>0
    # True instantaneous NS energy derivative at azimuthal swirl: pressure
    # and advection have no work against the azimuthal velocity.
    Et=s.Rational(8,3)*weighted(r**4*f*(fpp+4*fp/r))
    D=s.Rational(8,3)*weighted(3*r**2*f**2+2*r**3*f*fp+r**4*fp**2)
    Fv=s.Rational(4,3)*integ(r**4*f**2*(s.diff(chi,r,2)+2*s.diff(chi,r)/r),1,2)
    Fv2=-s.Rational(4,3)*integ(s.diff(chi,r)*r**2*s.diff(r**2*f**2,r),1,2)
    assert D>0 and Fv==Fv2 and Fv<=0
    assert Et==Fv-D and Et<0
    Rdot=-Et/K  # fixed energy level, R=1, nu=1
    assert Rdot>0
    # Independent first dilation derivative for w(x/ell), ell=1.
    shape_deriv=-s.Rational(8,3)*weighted(r**4*f*(f+r*fp))
    assert shape_deriv==3*E-K
    # An energy-preserving amplitude A=ell^-3/2 and Rdot=ell_dot
    # cancel in the full moving-cutoff chain rule.
    assert -3*E+shape_deriv+K==0
    # Nonzero inward transport variation for d=curl(z*w), as in LOCK21.
    J=s.integrate(s.expand(r**4*f**2),r)
    assert J.subs(r,0)==0
    B2=s.expand(s.cancel(-s.Rational(2,3)*J/r**3-r**2*f**2/3))
    flux1=s.Rational(8,5)*integ(s.diff(chi,r)*r**3*f*B2,1,2)
    work1=-s.Rational(8,5)*weighted(r**2*(r*f*s.diff(B2,r)+(3*f+r*fp)*B2))
    assert flux1==work1 and flux1>0
    rows.append({'k':k,'energy_over_pi':str(E),'radial_sensitivity_over_pi':str(K),
                 'initial_fixed_quantile_Rdot_nu1':float(Rdot),
                 'inward_inviscid_first_variation_over_pi':str(flux1),
                 'exact_local_balance':'PASS'})

# Exponent and integral checks for the borderline scalar clock, not a velocity field.
h=s.symbols('h',positive=True)
H=h**s.Rational(1,5); G=s.diff(H,h); R=h**s.Rational(2,5)
assert s.integrate(G,(h,0,1))==1
assert s.simplify(R**2*G)==s.Rational(1,5)
assert s.simplify(h**s.Rational(1,4)*H**s.Rational(3,4)-R)==0
assert s.simplify(H**5/h)==1
rng=Random(2207)
for i in range(512):
    q=F(rng.randint(1,99),100)
    hh=q**5; Hh=q; Gh=F(1,5)/q**4; Rh=q*q
    assert Rh**2*Gh==F(1,5)
    assert Rh**4==hh*Hh**3
    assert Hh**5==hh
    assert Hh*Rh**2==hh
    # (a+b)^2 <= 2(a^2+b^2), used for the atom budget.
    a=F(rng.randint(1,100),rng.randint(1,100)); b=F(rng.randint(1,100),rng.randint(1,100))
    assert 2*(a*a+b*b)-(a+b)**2==(a-b)**2
    # NS scaling: m,E -> m/lambda; H -> H/lambda; h -> h/lambda^2.
    # Raise all terms of the atom estimate to a square where necessary.
    lam=F(rng.randint(1,99),rng.randint(1,99)); m=a; E=b; nu=F(1,3)
    assert (m/lam)**6==m**6/lam**6
    assert (E/lam)**3*(Hh/lam)**5/(hh/lam**2)==(E**3*Hh**5/hh)/lam**6
    assert nu**2*(E/lam)*(Hh/lam)**2==(nu**2*E*Hh**2)/lam**3

print(json.dumps({'radial_profiles':rows,'exact_clock_exponents':'PASS',
                  'rational_clock_and_scaling_cases':512,
                  'scope':'initial-state polynomial integrals and scalar clock identities; no NS time trajectory',
                  'native_CORE':'NOT_RUN','universal_regularity':'UNKNOWN'},indent=2))
