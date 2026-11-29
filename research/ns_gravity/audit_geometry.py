#!/usr/bin/env python3
"""Exact reduced-model regression only; no NHC receipt."""
import itertools
import sympy as S

t,r=S.symbols('t r', real=True)
nu,al,y0,G=S.symbols('nu alpha y0 Gamma', positive=True)
y=S.Function('y')(t)
a=S.Function('alpha')(t)
W=G/(S.pi*y)*S.exp(-r*r/y)
def check(ok,msg):
    if not ok:
        raise RuntimeError(msg)
res=S.diff(W,t)-a*r*S.diff(W,r)/2-a*W-nu*(S.diff(W,r,2)+S.diff(W,r)/r)
check(S.simplify(res.subs(S.diff(y,t),4*nu-a*y))==0,'Gaussian residual')
for p in [S.Rational(1,2),S.Integer(1),S.Integer(2)]:
    sol=(1-t)*(y0-4*nu*S.log(1-t)) if p==1 else y0*(1-t)**p+4*nu*((1-t)**p-(1-t))/(1-p)
    check(S.simplify(S.diff(sol,t)+p/(1-t)*sol-4*nu)==0,'singular strain residual')
    check(S.simplify(sol.subs(t,0)-y0)==0 and S.limit(sol,t,1,dir='-')==0,'singular strain endpoints')
sol=4*nu/al+(y0-4*nu/al)*S.exp(-al*t)
check(S.simplify(S.diff(sol,t)+al*sol-4*nu)==0,'bounded strain residual')
u,y=S.symbols('u y')
f=[u*u,1-2*u*y]
mons=[u**i*y**(d-i) for d in range(1,4) for i in range(d+1)]
L=[S.Poly(S.diff(m,u)*f[0]+S.diff(m,y)*f[1],u,y) for m in mons]
rows=sorted(set().union(*(set(p.monoms()) for p in L)))
A=S.Matrix([[p.coeff_monomial(e) for p in L] for e in rows])
check(A.rank()==8 and len(A.nullspace())==1,'kernel mismatch')
I=u*(u*y-1)
check(S.expand(S.diff(I,u)*f[0]+S.diff(I,y)*f[1])==0,'invariant mismatch')
H=-S.Rational(2,3)/(1-t)
R=S.Rational(2,9)/(1-t)**2
b=(1-t)**S.Rational(2,3)
check(all(S.simplify(v)==0 for v in [S.diff(b,t)-b*H,S.diff(H,t)+H*H+R,S.diff(R,t)+3*H*R]),'dust residual')
check(S.simplify(-S.diff(H,t)-S.Rational(3,2)*H**2)==0,'dust Riccati')
print('PASS: exact Gaussian, constant strain, 3 singular strain controls, Lie rank 8/9, dust residuals. Research-only.')
