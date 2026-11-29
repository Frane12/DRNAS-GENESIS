"""GENESIS 0.21: exact structural test, dust + Lambda FLRW, fixed G.
Units 8*pi*G=c=1. a>0, rho=3*mu/a^3, Lambda=3*lam.
No claim of black-hole matching or nonlinear stability.
"""
import argparse, json, math, time
from fractions import Fraction as Q
from pathlib import Path

def parameters(task):
    k=task['k']; mu=Q(str(task['mu'])); lam=Q(str(task['lambda'])); a0=Q(str(task.get('a0',4)))
    if type(k) is not int or k not in (-1,0,1) or mu<0 or lam<0 or a0<=0 or any(abs(x)>1000 or x.denominator>10**9 for x in (mu,lam,a0)):
        raise ValueError('parameter range')
    return k,mu,lam,a0

def classify(task):
    k,m,l,a=parameters(task)
    P=l*a**3-k*a+m; slope=3*l*a*a-k; disc=4*k**3-27*l*m*m
    if P<=0: verdict='NO_CONTRACTING_INITIAL_DATA'
    elif k!=1 or l==0 or slope<=0 or disc<0: verdict='NO_BOUNCE_ON_BRANCH'
    elif disc==0: verdict='ASYMPTOTIC_DOUBLE_ROOT'
    else: verdict='BOUNCE_CERTIFIED'
    return dict(status=verdict,task=dict(k=k,mu=str(m),lambda_=str(l),a0=str(a)),P0=str(P),Pprime0=str(slope),discriminant_sign_term=str(disc),F='1')

def verify(task,cert):
    # Independent root isolation, not the discriminant classifier.
    import sympy as s
    k,m,l,a=parameters(task); x=s.symbols('a'); p=s.Poly(l*x**3-k*x+m,x)
    P=p.eval(a)
    if P<=0: expected='NO_CONTRACTING_INITIAL_DATA'
    else:
        roots=p.intervals(eps=s.Rational(1,10**12),inf=0,sup=s.Rational(a))
        positive=[(br,mult) for br,mult in roots if br[1]>0]
        expected='NO_BOUNCE_ON_BRANCH' if not positive else ('ASYMPTOTIC_DOUBLE_ROOT' if positive[-1][1]>1 else 'BOUNCE_CERTIFIED')
    # Check all declared fields from original polynomial, not producer logic.
    other=dict(status=expected,task=dict(k=k,mu=str(m),lambda_=str(l),a0=str(a)),P0=str(P),Pprime0=str(p.diff().eval(a)),discriminant_sign_term=str(4*k**3-27*l*m*m),F='1')
    if cert!=other: raise ValueError('certificate mismatch')
    return dict(status='VERIFIED_EXACT',classification=expected)

def simulate(task,method='DOP853',seconds=20):
    from scipy.integrate import solve_ivp
    import numpy as np
    from scipy.optimize import brentq
    if classify(task)['status']!='BOUNCE_CERTIFIED': raise ValueError('not a certified bounce')
    k,m,l,a0=parameters(task);m,l,a0=map(float,(m,l,a0))
    def energy(a):return l*a*a-k+m/a
    ab=brentq(energy,math.sqrt(k/(3*l)),a0,xtol=1e-14)
    v0=-math.sqrt(energy(a0));start=time.monotonic()
    def rhs(t,y):
        if time.monotonic()-start>seconds: raise TimeoutError('budget')
        a,v=y;return [v,l*a-m/(2*a*a)]
    def bounce(t,y):return y[1]
    bounce.direction=1
    def back(t,y):return y[0]-a0
    back.direction=1;back.terminal=True
    sol=solve_ivp(rhs,(0,1000),[a0,v0],method=method,rtol=1e-11,atol=1e-13,events=(bounce,back),dense_output=True)
    if not sol.success or not len(sol.t_events[0]) or not len(sol.t_events[1]): raise RuntimeError('integration did not reach return')
    tb=float(sol.t_events[0][0]);te=float(sol.t_events[1][0]); a,v=sol.sol(np.linspace(0,te,801)); acc=l*a-m/(2*a*a)
    resid=np.max(np.abs(v*v-(l*a*a-k+m/a))/(1+v*v+l*a*a+m/a))
    K=12*((acc/a)**2+((v*v+k)/a**2)**2)
    return dict(method=method,bounce_time=tb,return_time=te,a_min=float(sol.y_events[0][0][0]),root=ab,max_constraint_residual=float(resid),sampled_max_K=float(max(K)),rho_b=3*m/ab**3,lambda_density=3*l,nec_at_bounce=3*m/ab**3,sec_at_bounce=3*m/ab**3-6*l,curve=[[float(t),float(sol.sol(t)[0])] for t in np.linspace(0,te,41)])

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');a=p.parse_args()
    try:
        task=json.loads(Path(a.task).read_text()); result=verify(task,json.loads(Path(a.audit).read_text())) if a.audit else classify(task)
    except (ValueError,KeyError,TypeError,ZeroDivisionError) as e:result=dict(status='REJECTED',reason=str(e))
    print(json.dumps(result,indent=2));return int(result['status']=='REJECTED')
if __name__=='__main__':raise SystemExit(main())
