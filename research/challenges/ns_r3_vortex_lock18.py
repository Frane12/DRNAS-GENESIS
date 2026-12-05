import sympy as s
from fractions import Fraction as F
import json
from random import Random
# Independently replay the nonzero pressure-work seed from LOCK15.
r,c,A,B=s.symbols('r c A B',real=True)
expr=(3*c*c-1)*(A*(1-c*c)+B*(3*c*c-1))+2*B*(2*r*r-3)*c*c*(1-c*c)
assert s.simplify(s.integrate(s.expand(expr)*s.sqrt(1-c*c),(c,-1,1))-s.pi*(-3*A+(4*r*r-1)*B)/16)==0
rp=s.symbols('rp',positive=True)
assert s.pi**2/4*s.integrate(rp**5*s.exp(-4*rp**2),(rp,0,s.oo))==s.pi**2/256
# Exact physical time of a normalized abstract balance family, c=d=g=nu=1.
q=s.symbols('q',positive=True)
ell=2*q*q/(1-q)
assert s.simplify(s.diff(ell,q)*(q-1)/ell+1+2*(1/q-1))==0
T=s.integrate(ell**2/(1-q),(q,0,s.Rational(1,2)))
assert s.simplify(T-(24*s.log(2)-s.Rational(33,2)))==0
assert T>0
# Exact rational chain rules for general positive profile constants; these are algebra fixtures, not fitted fields.
rng=Random(1805)
for i in range(512):
    cw=F(rng.randint(1,9),rng.randint(1,9)); dw=F(rng.randint(1,9),rng.randint(1,9)); gw=dw*rng.randint(1,5)
    q0=cw/(2*dw); qx=q0*F(rng.randint(1,99),100)
    nu=F(rng.randint(1,9),rng.randint(1,9)); Ew=F(rng.randint(1,9),rng.randint(1,9)); Ww=F(rng.randint(1,9),rng.randint(1,9))
    Gw=gw*Ew; Pw=cw*Ww; Dw=dw*Ww
    E_ratio=((cw-dw*q0)/(cw-dw*qx))**int(gw/dw)
    ellx=(qx/q0)**2*E_ratio; ax=1/qx
    # sigma derivatives and physical time conversion.
    qsig=dw*qx-cw; asig=-qsig/qx**2; ellsig=ellx*(2*qsig/qx-gw)
    sigma_t=nu/ellx**2
    E=Ew*nu**2*ax**2*ellx; G=Gw*nu**2*ax**2/ellx
    W=Ww*nu**3*ax**3; D=Dw*nu**3*ax**3/ellx**2; P=Pw*nu**4*ax**4/ellx**2
    Et=Ew*nu**2*(2*ax*asig*ellx+ax**2*ellsig)*sigma_t
    Wt=3*Ww*nu**3*ax**2*asig*sigma_t
    assert Et==-nu*G
    assert Wt==3*(P-nu*D)
    assert P>nu*D and E>0
    E_terminal=Ew*nu**2/q0**2*((cw-dw*q0)/cw)**int(gw/dw)
    assert 0<E_terminal<E
# Rational exponents in q=1/A near terminal time, H~q and dt~q^4 dq.
exponents={'A':-1,'ell':2,'velocity':-3,'W':-3,'G':-4,'D':-7,'P':-8,'remaining_time':5}
assert exponents['G']+exponents['G']-exponents['W']+4==-1
assert exponents['D']-exponents['P']==1
for gamma in [F(i,16) for i in range(1,16)]:
    Lexp=(F(exponents['G'])-gamma)/2
    assert Lexp-exponents['velocity']>0
    assert exponents['remaining_time']>1+gamma
print(json.dumps({'seed_integral':'pi^2/256','normalized_example_T_exact':str(T),'normalized_example_T_approx':float(T),'rational_balance_cases':512,'gamma_cases':15,'q_exponents':exponents,'scope':'symbolic and rational algebra of balance-matching family, not NS trajectories','global_regularity':'UNKNOWN'},indent=2))
