"""HYP14: smooth-potential cuscuton reconstruction and weak-field tradeoff.
Research only; no NHC or physical certification. Units 8*pi*G=c=1, rho_c=1/3.
"""
import json
import sympy as s
import numpy as np
from scipy.integrate import solve_ivp


def run():
    u=s.symbols('u', real=True)
    e=s.symbols('eps', positive=True)
    r=s.symbols('rho', positive=True)
    w=s.sqrt(1-e)
    rho=1/(3*(1+u*u)); V=-e*rho-3*(1-e)*rho*rho
    H=w*u/(3*(1+u*u))
    phi=2/(3*w)*(s.atan(u)+(1-e)*u/(1+u*u))
    du=lambda f:s.diff(f,u)
    dt=lambda f:w*du(f)
    Vr=-e-6*(1-e)*r
    Vpp=s.factor(du(du(V)/du(phi))/du(phi))
    ident=s.Rational(3,2)*(1+Vr)/Vr
    checks={
        'friedmann':s.simplify(3*H*H-rho-V)==0,
        'conservation':s.simplify(dt(rho)+6*H*rho)==0,
        'raychaudhuri':s.simplify(dt(H)+rho-dt(phi)/2)==0,
        'scalar_constraint':s.simplify(du(V)/du(phi)-3*H)==0,
        'potential_hessian_identity':s.simplify(Vpp-ident.subs(r,rho))==0,
        'independent_evolution_denominator':s.simplify(du(phi)/2-du(H)-1/(3*w*(1+u*u)))==0,
        'bounce':H.subs(u,0)==0 and s.simplify(dt(H).subs(u,0)-(1-e)/3)==0,
        'limit_second_derivative':s.simplify(s.limit(Vpp,u,s.oo)+3*(1-e)/(2*e))==0,
        'central_second_derivative':s.simplify(Vpp.subs(u,0)-3*(1-e)/(2*(2-e)))==0,
        'GR_limit_ratio':s.simplify(s.limit((r-e*r-3*(1-e)*r*r)/r,r,0)-(1-e))==0,
    }
    checks={k:bool(v) for k,v in checks.items()}; assert all(checks.values()),checks
    rows=[]; T=100.; ts=np.linspace(0,T,1001)
    for ep in [.001,.01,.05,.1,.25]:
      om=np.sqrt(1-ep)
      for frac in [0.,.5,1.]:
       for ang in [0.,np.pi/6]:
        d=2/3*np.sqrt(frac)*np.cos(ang+np.arange(3)*2*np.pi/3)
        def ode(t,y):
          q,rm,ss=y[:3]; h=om*q/(3*(1+q*q)); tot=rm+ss
          return np.r_[3*om*(1+q*q)*tot,-6*h*rm,-6*h*ss,h+d*np.sqrt(max(ss,0)/(frac/3)) if frac else np.full(3,h)]
        y0=np.r_[0.,(1-frac)/3,frac/3,0.,0.,0.]
        l=solve_ivp(ode,(0,-T),y0,t_eval=-ts,rtol=1e-10,atol=1e-12,method='DOP853'); rr=solve_ivp(ode,(0,T),y0,t_eval=ts,rtol=1e-10,atol=1e-12,method='DOP853'); assert l.success and rr.success
        time=np.r_[-ts[:0:-1],ts]; Y=np.c_[l.y[:,:0:-1],rr.y]; q,rm,ss=Y[:3]; total=rm+ss; h=om*q/(3*(1+q*q)); rrho=1/(3*(1+q*q)); vv=-ep*rrho-3*(1-ep)*rrho**2
        cons=3*h*h-total-vv
        exact=om*time
        loga=np.log1p(exact*exact)/6+d[:,None]*np.arcsinh(exact)/om
        hi=om*exact/(3*(1+exact*exact))+d[:,None]/np.sqrt(1+exact*exact)
        hid=om*om*(1-exact*exact)/(3*(1+exact*exact)**2)-d[:,None]*om*exact/(1+exact*exact)**1.5
        kval=4*np.sum((hid+hi*hi)**2,axis=0)+4*sum(hi[i]**2*hi[j]**2 for i in range(3) for j in range(i+1,3))
        rows.append(dict(eps=ep,shear_fraction=frac,angle=float(ang),samples=len(time),K_bounce=float(kval[1000]),K_max_sample=float(kval.max()),max_constraint=float(np.max(abs(cons))),max_log_scale_error=float(np.max(abs(Y[3:]-loga))),max_clock_error=float(np.max(abs(q-exact)))))
    assert max(x['max_constraint'] for x in rows)<1e-7
    assert max(x['max_log_scale_error'] for x in rows)<1e-5
    tradeoff=[dict(eps=ep,relative_low_density_H2_deficit=ep,limit_Vpp=-1.5*(1-ep)/ep) for ep in [.001,.01,.05,.1,.25]]
    return dict(checks=checks,expressions=dict(H=str(H),rho=str(rho),V=str(V),phi=str(phi),Vpp=str(Vpp),general_hessian_identity=str(ident)),tradeoff=tradeoff,rows=rows,physical_validation=False,nhc_status='UNKNOWN',scope='Homogeneous Bianchi I with timelike cuscuton and stiff matter. Smooth field-range endpoint extension for eps>0; exact bare-G weak-density GR normalization fails. No inhomogeneous stability or causal completion.')

if __name__=='__main__':print(json.dumps(run(),indent=2))
