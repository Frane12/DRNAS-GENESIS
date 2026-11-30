"""GRAV05: observer curvature response and causal memory, fixed-background tests."""
import json, itertools as it
import sympy as s
from scipy.integrate import quad

def run():
    k,z,alpha,ell=s.symbols('k z alpha ell',positive=True)
    eta=s.diag(-1,1,1,1)
    # orthonormal frame on the central pp-wave geodesic, dU(e0)=dU(e1)=alpha
    n=s.Matrix([alpha,alpha,0,0]); ex=s.Matrix([0,0,1,0]); ey=s.Matrix([0,0,0,1])
    A=n*ex.T-ex*n.T; B=n*ey.T-ey*n.T
    inds=list(it.product(range(4),repeat=4))
    R={i:k/z**2*(-A[i[0],i[1]]*A[i[2],i[3]]+B[i[0],i[1]]*B[i[2],i[3]]) for i in inds}
    signed=s.factor(sum(v*v*(-1)**i.count(0) for i,v in R.items()))
    P=s.factor(sum(v*v for v in R.values()))
    Ric=s.Matrix(4,4,lambda b,d:sum(eta[a,a]*R[a,b,a,d] for a in range(4)))
    E=s.factor(sum(R[i,0,j,0]**2 for i in range(1,4) for j in range(1,4)))
    x,cs,q,J=s.symbols('x cs q J', positive=True)
    u=s.Matrix([1,0,0,0]); H=eta+2*u*u.T
    Aop=eta+(1-1/cs**2)*u*u.T
    beta=s.symbols('beta',real=True)
    # Under a boost along propagation dU(e0')=alpha*exp(beta).
    n2=s.Matrix([alpha*s.exp(beta),alpha*s.exp(beta),0,0]); A2=n2*ex.T-ex*n2.T; B2=n2*ey.T-ey*n2.T
    P2=s.factor(sum((k/z**2*(-A2[i[0],i[1]]*A2[i[2],i[3]]+B2[i[0],i[1]]*B2[i[2],i[3]]))**2 for i in inds))
    sat=J/(1+J)
    checks={
      'observer_metric_positive':H==s.eye(4),
      'pp_wave_ricci_zero':Ric==s.zeros(4),
      'pp_wave_signed_norm_zero':signed==0,
      'pp_wave_positive_norm':s.simplify(P-32*k**2*alpha**4/z**4)==0,
      'pp_wave_tidal_norm':s.simplify(E-2*k**2*alpha**4/z**4)==0,
      'proper_time_scaling':s.simplify(P.subs(z,alpha*x)-32*k**2/x**4)==0,
      'observer_dependence':s.simplify(P2-P*s.exp(4*beta))==0,
      'saturation_loses_bound':s.limit(sat,J,s.oo)==1 and s.limit(J,J,s.oo)==s.oo,
      'memory_lower_bound_integral':s.simplify(s.integrate(q**-4,(q,x,2*x))-s.Rational(7,24)/x**3)==0,
      'fixed_background_principal_symbol':Aop==s.diag(-1/cs**2,1,1,1),
    }
    checks={key:bool(v) for key,v in checks.items()}
    if not all(checks.values()):raise AssertionError(checks)
    # ell=k=1, x=remaining proper time, zero memory at x=1.
    rows=[]
    for xx in [0.5,0.2,0.1,0.05,0.02,0.01,0.005,0.001]:
        # scale integration variable to avoid a badly resolved endpoint
        import math
        raw=32/xx**3*quad(lambda y:math.exp(-xx*(y-1))/y**4,1,1/xx,epsabs=1e-12)[0]
        capped=quad(lambda y:math.exp(-(y-xx))*32/(y**4+32),xx,1,epsabs=1e-12)[0]
        rows.append(dict(remaining_time=xx,raw_curvature=32/xx**4,raw_memory=raw,scaled_memory=raw*xx**3,capped_memory=capped))
    return dict(checks=checks,values=dict(pp_curvature_norm=str(P),tidal_norm=str(E),boosted_norm=str(P2),principal_tensor=str(Aop)),numeric=rows,physical_validation=False,nhc_status='UNKNOWN',scope='Local observer-dependent tensor norm, causal transport memory and fixed-background hyperbolic principal symbol only; no coupled gravitational dynamics or novelty claim.')
if __name__=='__main__':print(json.dumps(run(),indent=2))
