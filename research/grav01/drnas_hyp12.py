"""HYP12: acoustic-clock reconstruction and kinetic/velocity phase-volume bound.
Quadratic research model only, not a full covariant action or NHC certificate.
"""
import json
import numpy as np
import sympy as s
from scipy.integrate import solve_ivp, cumulative_trapezoid, quad


def run():
    e,p,c0,k=s.symbols('eta p c0 k',real=True)
    a=s.cosh(e); G=2*a**(-2*p); K=a**2*G
    c=c0*a**(-2*(1-p)); F=G*c*c
    # q''+(K'/K)q'+c^2 k^2 q=0; ds/de=c.
    checks={
      'constant_acoustic_impedance':s.simplify(K*c-2*c0)==0,
      'cancellation_of_acoustic_friction':s.simplify(s.diff(c,e)+s.diff(K,e)*c/K)==0,
      'p0_positive_constant_kinetic':s.simplify(G.subs(p,0)-2)==0,
      'p0_acoustic_clock':s.simplify(s.diff(c0*s.tanh(e),e)-c.subs(p,0))==0,
      'p1_constant_speed':s.simplify(c.subs(p,1)-c0)==0,
      'p1_vanishing_kinetic':s.limit(G.subs(p,1),e,s.oo)==0,
      'p0_vanishing_speed':s.limit(c.subs(p,0),e,s.oo)==0,
    }
    # Two arbitrary symmetric kinetic components + arbitrary gyroscopic part.
    u,v,w,du,dv,dw,b=s.symbols('u v w du dv dw b',real=True)
    M=s.Matrix([[u,v],[v,w]]); D=s.Matrix([[du,dv],[dv,dw]]); J=s.Matrix([[0,b],[-b,0]])
    checks['trace_gyroscopic_zero']=s.simplify(s.trace(M.inv()*J))==0
    checks['trace_logdet_identity']=s.simplify(s.trace(M.inv()*D)-(du*w+u*dw-2*v*dv)/M.det())==0
    checks={key:bool(value) for key,value in checks.items()}; assert all(checks.values()),checks
    rows=[]; speed=1/np.sqrt(2)
    for T in (20.,100.):
      E=np.arcsinh(T); ts=np.linspace(-E,0,1001)
      for pp in (0.,.25,.5,.75,1.):
        ci=speed/(1+T*T)**(1-pp)
        gain=[]
        for kk in (.1,1.,10.,30.):
          def mat(e):
            cc=speed/np.cosh(e)**(2*(1-pp))
            return np.array([[0.,1.],[-kk*kk*cc*cc,-2*(1-pp)*np.tanh(e)]])
          sol=solve_ivp(lambda e,y:(mat(e)@y.reshape(2,2)).ravel(),(-E,0),np.eye(2).ravel(),t_eval=ts,rtol=1e-11,atol=1e-13,method='DOP853');assert sol.success
          U=sol.y.T.reshape(-1,2,2); mid=U[-1]; sv=np.linalg.svd(mid,compute_uv=False)
          phase=kk*quad(lambda z:speed/np.cosh(z)**(2*(1-pp)),-E,0,epsabs=1e-12)[0]
          exact=np.array([[np.cos(phase),np.sin(phase)/(kk*ci)],[-kk*speed*np.sin(phase),speed/ci*np.cos(phase)]])
          err=float(np.max(np.abs(mid-exact))/max(1.,np.max(np.abs(exact))))
          det=float(np.linalg.det(mid)); target=speed/ci
          gain.append(dict(k=kk,max_q_unit_q=float(np.max(np.abs(U[:,0,0]))),bounce_sigma=float(sv[0]),relative_exact_error=err,relative_det_error=abs(det/target-1)))
        rows.append(dict(T=T,p=pp,min_G=2/(1+T*T)**pp,min_cs2=ci*ci,min_F=2/(1+T*T)**pp*ci*ci,lower_bound=np.sqrt(speed/ci),max_q_unit_q=max(r['max_q_unit_q'] for r in gain),max_bounce_sigma=max(r['bounce_sigma'] for r in gain),modes=gain))
    assert max(r['relative_exact_error'] for row in rows for r in row['modes'])<1e-7
    assert max(r['relative_det_error'] for row in rows for r in row['modes'])<1e-7
    return dict(checks=checks,rows=rows,physical_validation=False,nhc_status='UNKNOWN',scope='Fixed HYP09 FLRW background; quadratic scalar reconstruction only. Acoustic-time stability is for a specific norm, not uniform physical stability. General phase-space determinant bound assumes positive smooth velocity Hessian and regular first-order equations.')

if __name__=='__main__':print(json.dumps(run(),indent=2))
