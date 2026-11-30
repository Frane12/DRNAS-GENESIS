"""HYP13: cuscuton inverse reconstruction, homogeneous Bianchi I stress test.
Not an inhomogeneous stability or NHC certificate. Units 8*pi*G=c=1.
"""
import json
import sympy as s
import numpy as np
from scipy.integrate import solve_ivp

def run():
    t=s.symbols('t',real=True)
    H=t/(3*(1+t*t)); a=(1+t*t)**s.Rational(1,6)
    rho=1/(3*(1+t*t)); V=-1/(3*(1+t*t)**2)
    phi=s.Rational(2,3)*(s.atan(t)+t/(1+t*t))
    pd=s.diff(phi,t); Vp=s.simplify(s.diff(V,t)/pd)
    Vpp=s.factor(s.diff(Vp,t)/pd)
    d1,d2=s.symbols('d1 d2',real=True); ds=[d1,d2,-d1-d2]
    Hi=[H+d/s.sqrt(1+t*t) for d in ds]
    K=4*sum((s.diff(h,t)+h*h)**2 for h in Hi)+4*sum(Hi[i]**2*Hi[j]**2 for i in range(3) for j in range(i+1,3))
    S2=sum(d*d for d in ds)
    checks={
      'friedmann':s.simplify(3*H**2-rho-V)==0,
      'raychaudhuri':s.simplify(s.diff(H,t)+rho-pd/2)==0,
      'cuscuton_constraint':s.simplify(Vp-3*H)==0,
      'stiff_conservation':s.simplify(s.diff(rho,t)+6*H*rho)==0,
      'scale':s.simplify(s.diff(a,t)/a-H)==0,
      'bounce':H.subs(t,0)==0 and s.diff(H,t).subs(t,0)==s.Rational(1,3),
      'shear_evolution':all(s.simplify(s.diff(h-H,t)+3*H*(h-H))==0 for h in Hi),
      'mean_expansion':s.simplify(sum(Hi)-3*H)==0,
      'central_K':s.expand(K.subs(t,0)-s.Rational(4,3)-s.Rational(8,3)*S2-3*S2**2)==0,
      'potential_second_derivative':s.simplify(Vpp-3*(1-t*t)/4)==0,
      'constraint_inversion_denominator':s.simplify(pd/2-s.diff(H,t)-rho)==0,
      'field_range':s.limit(phi,t,s.oo)==s.pi/3 and s.limit(phi,t,-s.oo)==-s.pi/3,
    }
    checks={k:bool(v) for k,v in checks.items()}; assert all(checks.values()),checks
    rows=[]; T=100.; ts=np.linspace(0,T,1001)
    for frac in [0.,.1,.25,.5,.75,.9,1.]:
      for ang in [0.,np.pi/6,np.pi/3]:
        d=(2/3)*np.sqrt(frac)*np.cos(ang+np.arange(3)*2*np.pi/3)
        # Independent homogeneous evolution. q labels phi(q), not a pre-set time.
        # Scalar constraint gives H(q), Raychaudhuri gives qdot from total stiff density.
        def ode(time,y):
          q,rm,ss=y[:3]; hh=q/(3*(1+q*q)); total=rm+ss
          return np.r_[3*(1+q*q)*total,-6*hh*rm,-6*hh*ss,hh+d*np.sqrt(max(ss,0)/(frac/3)) if frac else np.full(3,hh)]
        y0=np.r_[0.,(1-frac)/3,frac/3,0.,0.,0.]
        l=solve_ivp(ode,(0,-T),y0,t_eval=-ts,rtol=1e-10,atol=1e-12,method='DOP853'); r=solve_ivp(ode,(0,T),y0,t_eval=ts,rtol=1e-10,atol=1e-12,method='DOP853'); assert l.success and r.success
        time=np.r_[-ts[:0:-1],ts]; Y=np.c_[l.y[:,:0:-1],r.y]; q,rm,ss=Y[:3]; h=q/(3*(1+q*q)); cons=3*h*h-rm-ss+1/(3*(1+q*q)**2)
        loga=np.log1p(time*time)/6+d[:,None]*np.arcsinh(time)
        hi=time/(3*(1+time*time))+d[:,None]/np.sqrt(1+time*time)
        hid=(1-time*time)/(3*(1+time*time)**2)-d[:,None]*time/(1+time*time)**1.5
        kval=4*np.sum((hid+hi*hi)**2,axis=0)+4*sum(hi[i]**2*hi[j]**2 for i in range(3) for j in range(i+1,3))
        rows.append(dict(shear_fraction=frac,angle=float(ang),d=d.tolist(),K_bounce=float(kval[1000]),K_max_sample=float(kval.max()),max_constraint=float(np.max(abs(cons))),max_q_error=float(np.max(abs(q-time))),max_log_scale_error=float(np.max(abs(Y[3:]-loga))),max_density=float(np.max(rm+ss))))
    assert max(x['max_constraint'] for x in rows)<1e-7
    assert max(x['max_log_scale_error'] for x in rows)<1e-5
    return dict(checks=checks,expressions=dict(a=str(a),H=str(H),rho=str(rho),V=str(V),phi=str(phi),Vpp=str(Vpp)),rows=rows,scope='Exact Bianchi I family, homogeneous integrations only, timelike cuscuton branch; no inhomogeneous, nonlinear PDE, observational or NHC certification.',physical_validation=False,nhc_status='UNKNOWN')

if __name__=='__main__':print(json.dumps(run(),indent=2))
