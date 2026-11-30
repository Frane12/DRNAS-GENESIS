"""GRAV08: inverse reconstruction of a finite, perturbatively stable KGB bounce.
Research-only; no claim of nonlinear stability or global regularity.
"""
import json
import sympy as s
import numpy as np
from scipy.integrate import solve_ivp

def run():
    t=s.symbols('t', real=True)
    H=t/10; a=s.exp(t*t/20); theta=-1/(5-2*t)
    b=2*(H-theta); bp=s.diff(b,t)
    A=s.factor(bp-2*s.diff(H,t)-3*b*H)
    V=s.factor(3*H**2-A/2-3*b*H+bp/2)
    Fs=s.factor(H/theta-s.diff(theta,t)/theta**2-1)
    kap=s.factor(2*Fs*theta**2-(A/2+3*b*H-bp+3*b*b/4))
    Sigma=A/2+kap+6*b*H-bp-3*H**2
    Gs=s.factor(Sigma/theta**2+3)
    # Independent lapse and scale-factor variations, before imposing phi=t.
    T=s.symbols('T',real=True); q,N,p=[s.Function(z)(T) for z in ('q','N','p')]
    B,K,C,W=[s.Function(z)(p) for z in ('b','A','kap','V')]
    dp=s.diff(p,T); dq=s.diff(q,T); X=dp**2/(2*N**2)
    Lag=-3*q*dq*dq/N+N*q**3*(K*X+C*(X-s.Rational(1,2))**2-W)+B*q*q*dq*dp**3/N**3-s.diff(B,p)*q**3*dp**4/(6*N**3)
    unit={N:1,s.diff(N,T):0}
    el=[s.diff(Lag,N),(s.diff(s.diff(Lag,dq),T)-s.diff(Lag,q)),(s.diff(s.diff(Lag,dp),T)-s.diff(Lag,p))]
    # substitute functions and jets with actual reconstructed expressions
    repl={B:b.subs(t,p),K:A.subs(t,p),C:kap.subs(t,p),W:V.subs(t,p)}
    for fn,expr in list(repl.items()):
        for order in (1,2):repl[s.diff(fn,p,order)]=s.diff(expr,p,order)
    bg={q:a.subs(t,T),s.diff(q,T):s.diff(a,t).subs(t,T),s.diff(q,T,2):s.diff(a,t,2).subs(t,T),p:T,dp:1,s.diff(p,T,2):0}
    residuals=[s.simplify(e.subs(unit).subs(repl,simultaneous=True).doit().subs(bg,simultaneous=True)) for e in el]
    checks={'lapse':residuals[0]==0,'scale_equation':residuals[1]==0,'scalar_equation':residuals[2]==0,'theta':s.simplify(H-b/2-theta)==0,'Fs':s.simplify(Fs-(1-t/2+t*t/5))==0,'Gs':s.simplify(Gs-2*Fs)==0,'subluminal':s.simplify(Fs/Gs-s.Rational(1,2))==0,'positive_Fs_global_polynomial':s.expand(Fs-(t-s.Rational(5,4))**2/5-s.Rational(11,16))==0,'monotone_xi':s.simplify(s.diff(a/theta,t)-a*(1+Fs))==0,'bounce':H.subs(t,0)==0 and s.diff(H,t)==s.Rational(1,10)}
    checks={k:bool(v) for k,v in checks.items()}
    if not all(checks.values()):raise AssertionError((checks,residuals))
    # Independent numerical evolution of background from EL equations.
    v,h,d,hd=s.symbols('v h d hd',real=True)
    # Extract general homogeneous equations via same variational expressions.
    subs2={dq:q*h,s.diff(q,T,2):q*(hd+h*h),dp:v,s.diff(p,T,2):d}
    ee=[s.factor((e/q**n).subs(unit).subs(subs2,simultaneous=True).subs(repl,simultaneous=True).doit()) for e,n in zip(el,[3,2,3])]
    ee=[e.subs(p,t) for e in ee]
    # coefficients as functions of phi, H, velocity
    mat,rhs=s.linear_eq_to_matrix(ee[1:],(hd,d))
    mf=s.lambdify((t,h,v),mat,'numpy',cse=True); rf=s.lambdify((t,h,v),rhs,'numpy',cse=True); cf=s.lambdify((t,h,v),ee[0],'numpy',cse=True)
    def ode(ti,y):
        aa,hh,pp,vv=y
        hdot,ddot=np.linalg.solve(mf(pp,hh,vv),rf(pp,hh,vv).reshape(2))
        return [aa*hh,hdot,vv,ddot]
    runs=[]
    for T0 in [.2,.5,1.,1.5,2.]:
        ts=np.linspace(-T0,T0,2001)
        l=solve_ivp(ode,[0,-T0],[1,0,0,1],t_eval=ts[:1001][::-1],rtol=1e-11,atol=1e-13,method='DOP853')
        r=solve_ivp(ode,[0,T0],[1,0,0,1],t_eval=ts[1000:],rtol=1e-11,atol=1e-13,method='DOP853')
        if not(l.success and r.success):raise RuntimeError('integration failed')
        Y=np.c_[l.y[:,::-1],r.y[:,1:]]
        exact=np.array([np.exp(ts**2/20),ts/10,ts,np.ones_like(ts)])
        fs=np.asarray(s.lambdify(t,Fs,'numpy')(ts)); gs=2*fs
        cons=np.array([float(cf(pp,hh,vv)) for _,hh,pp,vv in Y.T])
        runs.append(dict(T=T0,samples=len(ts),min_Fs=float(fs.min()),min_Gs=float(gs.min()),cs2=.5,min_abs_theta=float(np.min(np.abs(1/(5-2*ts)))),max_background_error=float(np.max(np.abs(Y-exact))),max_constraint=float(np.max(np.abs(cons)))))
    return dict(checks=checks,functions={k:str(s.factor(z)) for k,z in dict(b=b,A=A,V=V,kap=kap,Fs=Fs,Gs=Gs,theta=theta).items()},runs=runs,physical_validation=False,nhc_status='UNKNOWN',scope='Exact reconstructed flat FLRW trajectory on t<5/2; quadratic scalar and tensor perturbations for finite intervals, no nonlinear or global stability; coefficients singular at t=5/2; no black hole or observational claim.')
if __name__=='__main__':print(json.dumps(run(),indent=2))
