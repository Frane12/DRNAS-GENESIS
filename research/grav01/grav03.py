"""GRAV03: magnetic NED reconstruction, finite curvature and characteristic obstruction."""
import json
import sympy as s
from scipy.integrate import quad
from scipy.optimize import brentq

def run():
    X,b,r,a,c=s.symbols('X b r a c', positive=True)
    H=X/(1+X/b)
    D=s.factor(s.diff(H,X)+2*X*s.diff(H,X,2))
    rho=c/(r**4+a**4)
    # m'(r)=4*pi*r^2*rho, m(0)=0; metric lapse h=1-2m/r.
    m3=4*s.pi*c/(3*a**4)
    h0=1-2*m3*r*r
    K0=s.limit(s.diff(h0,r,2)**2+4*(s.diff(h0,r)/r)**2+4*((1-h0)/r**2)**2,r,0)
    pt=s.factor(-rho-r*s.diff(rho,r)/2)
    checks={
      'maxwell_limit':s.limit(H/X,X,0)==1,
      'bounded_density':s.limit(H,X,s.oo)==b,
      'positive_H_X':s.diff(H,X).subs(X,b)>0,
      'characteristic_factor':s.simplify(D-(1-3*X/b)/(1+X/b)**3)==0,
      'negative_characteristic_at_X_b':D.subs(X,b)==-s.Rational(1,4),
      'central_curvature':s.simplify(K0-24*(2*m3)**2)==0,
      'tangential_NEC':s.simplify(rho+pt-2*c*r**4/(r**4+a**4)**2)==0,
      'conservation':s.simplify(s.diff(-rho,r)-2*(pt+rho)/r)==0,
    }
    checks={k:bool(v) for k,v in checks.items()}
    if not all(checks.values()):raise AssertionError(checks)
    def I(x):return quad(lambda t:t*t/(1+t**4),0,x,epsabs=1e-12,epsrel=1e-12)[0]
    xm=brentq(lambda x:x**3/(1+x**4)-I(x),1,10,xtol=1e-12)
    critical=xm/I(xm)
    rows=[]
    for mu in [0.8*critical,critical,1.2*critical,2*critical]:
        h=lambda x:1-mu*I(x)/x
        roots=[] if mu<critical else [xm] if mu==critical else [brentq(h,1e-5,xm),brentq(h,xm,100)]
        rows.append({'mu':mu,'horizons_r_over_a':roots,'minimum_lapse':h(xm),'horizon_residuals':[h(x) for x in roots]})
    return {'checks':checks,'critical_mu':critical,'critical_radius_r_over_a':xm,'characteristic_boundary_r_over_a':3**0.25,'horizon_sweep':rows,'central_K':str(K0),'nhc_status':'UNKNOWN','physical_validation':False,'scope':'Static spherical GR with one magnetic NED invariant X; regular metric does not imply regular electromagnetic field or well-posed evolution.'}

if __name__=='__main__':print(json.dumps(run(),indent=2))
