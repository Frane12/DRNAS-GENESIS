#!/usr/bin/env python3
"""Reduced model local regression, numerical extrema (not NHC receipts)."""
import numpy as np
import sympy as S
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def check(ok,msg):
    if not ok:
        raise RuntimeError(msg)
p,a,w,K,t=S.symbols('p alpha W K t',real=True)
B=a-w
f=K*p-a
g=a*w-w*w
check(S.expand(f-g-(f-w*B))==0,'balance')
check(S.expand(f-K*p)==-a,'reservoir')
u=1/(1-t)
check(S.simplify(S.diff(u,t)-u*u)==0,'singular feedback')
check(S.simplify(S.diff(u,t)-(2*u*u-u*u))==0,'singular amplitude')

for K0 in (1,2,4,8):
    def alpha(t):
        return K0*t*np.exp(-t)
    def calc(step, tol):
        sol=solve_ivp(lambda t,y:[1-alpha(t)*y[0]],(0,20),[1],
                      dense_output=True,max_step=step,rtol=tol,atol=tol*.01)
        check(sol.success,'integration failed')
        ts=np.linspace(0,20,2001)
        def bal(t):
            return alpha(t)*sol.sol(t)[0]-1
        roots=[brentq(bal,l,r,xtol=1e-12) for l,r in zip(ts[:-1],ts[1:]) if bal(l)*bal(r)<0]
        return [(float(t),float(1/sol.sol(t)[0])) for t in roots]
    coarse=calc(.05,1e-9)
    fine=calc(.01,1e-12)
    check(len(coarse)==len(fine),'extrema count mismatch')
    if fine:
        check(np.max(np.abs(np.array(coarse)-np.array(fine)))<1e-7,'convergence mismatch')
    check(len(fine)==(2 if K0>=4 else 0),'pulse controls')
    print(K0,fine)
print('PASS: exact reduced identities and numerical convergence controls. No NHC or PDE claim.')
