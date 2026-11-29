"""HYP11: two-field quadratic transfer and phase-space volume obstruction.
Fixed FLRW background; no nonlinear, NHC or physical certificate.
"""
import json
import numpy as np
import sympy as s
from scipy.integrate import solve_ivp


def run():
    e,g,k,M=s.symbols('eta g k M', real=True)
    a=s.cosh(e); h=s.tanh(e)
    q=s.Function('q')(e); x=s.Function('x')(e)
    L=a*a*(s.diff(q,e)**2+s.diff(x,e)**2-k*k*(q*q+x*x)/2-M*M*x*x)/2+g*x*s.diff(q,e)
    # Both modes have c_s^2=1/2. The second has extra conformal mass M^2.
    eq=[s.simplify((s.diff(s.diff(L,s.diff(z,e)),e)-s.diff(L,z))/a**2) for z in (q,x)]
    A=s.Matrix([[0,0,1,0],[0,0,0,1],[-k*k/2,0,-2*h,-g/a**2],[0,-k*k/2-M*M,g/a**2,-2*h]])
    checks={'q_euler_lagrange':s.simplify(eq[0]-(s.diff(q,e,2)+2*h*s.diff(q,e)+k*k*q/2+g*s.diff(x,e)/a**2))==0,'x_euler_lagrange':s.simplify(eq[1]-(s.diff(x,e,2)+2*h*s.diff(x,e)+(k*k/2+M*M)*x-g*s.diff(q,e)/a**2))==0,'trace':s.simplify(s.trace(A)+4*h)==0,'positive_velocity_hessian':s.hessian(L,[s.diff(q,e),s.diff(x,e)])==a*a*s.eye(2),'coupling_does_no_velocity_work':s.simplify((s.Matrix([s.diff(q,e),s.diff(x,e)]).T*s.Matrix([[0,-g],[g,0]])*s.Matrix([s.diff(q,e),s.diff(x,e)]))[0])==0}
    checks={key:bool(v) for key,v in checks.items()};assert all(checks.values()),checks
    rows=[]
    for T in (20.,100.):
      E=np.arcsinh(T); ts=np.linspace(-E,E,1001)
      for kk in (.1,1.,10.):
       for mm in (.5,2.):
        for gg in (0.,1.,10.,100.):
         def mat(t):
          hh=np.tanh(t); c=gg/np.cosh(t)**2
          return np.array([[0,0,1,0],[0,0,0,1],[-kk*kk/2,0,-2*hh,-c],[0,-kk*kk/2-mm*mm,c,-2*hh]])
         sol=solve_ivp(lambda t,y:(mat(t)@y.reshape(4,4)).ravel(),(-E,E),np.eye(4).ravel(),t_eval=ts,rtol=1e-10,atol=1e-12,method='DOP853');assert sol.success
         U=sol.y.T.reshape(-1,4,4); mid=U[500]; sv=np.linalg.svd(mid,compute_uv=False)
         logdet=np.linalg.slogdet(mid)[1]; target=2*np.log1p(T*T)
         rows.append(dict(T=T,k=kk,M=mm,g=gg,bounce_gain=float(sv[0]),det_relative_error=float(abs(np.expm1(logdet-target))),lower_bound=float(np.sqrt(1+T*T)),max_q_from_unit_q=float(np.max(np.abs(U[:,0,0]))),max_chi_from_unit_q=float(np.max(np.abs(U[:,1,0])))))
    assert max(r['det_relative_error'] for r in rows)<1e-4
    assert all(r['bounce_gain']>=r['lower_bound']*(1-1e-8) for r in rows)
    return dict(checks=checks,rows=rows,physical_validation=False,nhc_status='UNKNOWN',scope='Fixed HYP09 FLRW background, quadratic two-field toy model, conformal-time field/velocity norm with fixed normalization. No physical instability theorem or covariant full action. Coupling transfers energy between fields; time-dependent background can exchange energy.')

if __name__=='__main__':print(json.dumps(run(),indent=2))
