"""Bounded autonomous polynomial triangular-coordinate search; not a general ODE solver."""
import sympy as S
from math import gcd
from .audit06 import parse,verify,digest
x,y,q,r,v=S.symbols('x y q r v')

def enc(f,vars):return [[str(c),list(m)] for m,c in sorted(S.Poly(f,*vars).terms()) if c]
def expr(p):return sum(S.Rational(c.numerator,c.denominator)*x**m[0]*y**m[1] for m,c in p.items())
def change(f,old,new):return S.expand(f.subs(dict(zip(old,new)),simultaneous=True))
def energy(G):
    g,h=G
    if S.expand(g-v)==0:
        damping=-S.Poly(h,q,v).coeff_monomial(v)
        force=S.expand(-h-damping*v)
        if force.has(v) or damping<0:return None
        p=S.Poly(force,q)
        if any(m[0] not in (1,3) or c<0 for m,c in p.terms() if c) or not p.as_expr():return None
        return S.integrate(force,q)+v**2/2
    if not g.has(v) and not h.has(q):return q*q+v*v
    return None

def search(t):
    F=list(map(expr,parse(t))); trace=[]
    # First rows of bounded unimodular / rational linear bases. A complementary coordinate is chosen automatically.
    dirs=[(1,0),(0,1),(1,1),(1,-1),(2,1),(2,-1),(1,2),(1,-2)]
    for a,b in dirs:
        T=S.Matrix([[a,b],[0,1] if a else [1,0]]); B=T.inv(); z=T*S.Matrix([x,y]); back=B*S.Matrix([q,r]); H=[change(f,(x,y),back) for f in T*S.Matrix(F)];g,h=H
        candidates=[]
        # q' = alpha*r + p(q): choose v=q' (the ODE itself suggests the shear).
        alpha=S.diff(g,r)
        if alpha.is_Rational and alpha!=0:
            p=S.expand(g-alpha*r)
            if not p.has(r) and S.Poly(p,q).degree()<=4:
                candidates.append(('velocity_coordinate',g,(v-p)/alpha))
        # q'=g(q), r'=beta*r+forcing(q). Solve exact homological equation for shear.
        beta=S.diff(h,r)
        if not g.has(r) and beta.is_Rational:
            forcing=S.expand(h-beta*r)
            if not forcing.has(r):
                co=S.symbols('c1:5'); P=sum(c*q**i for i,c in enumerate(co,1))
                eq=S.Poly(S.expand(forcing+beta*P-S.diff(P,q)*g),q)
                for sol in S.linsolve(eq.all_coeffs(),co):
                    # Free coefficients may be zero; choose the simplest solution.
                    pp=S.expand(P.subs(dict(zip(co,sol)),simultaneous=True).subs(dict.fromkeys(co,0)))
                    if all(c.is_Rational for c in S.Poly(pp,q).coeffs()):candidates.append(('homological_shear',r-pp,v+pp))
        for method,phi2,rback in candidates:
            trace.append({'direction':[a,b],'method':method})
            phi=[z[0],change(phi2,(q,r),z)];psi=list(B*S.Matrix([q,rback])); G=[change(sum(S.diff(p,z)*f for z,f in zip((x,y),F)),(x,y),psi) for p in phi]
            V=energy(G)
            if V is None:continue
            W=change(V,(q,v),phi);L=S.expand(sum(S.diff(V,z)*f for z,f in zip((q,v),G)));R=S.expand(sum(S.diff(W,z)*f for z,f in zip((x,y),F)))
            c={'task_sha256':digest(t),'phi':[enc(p,(x,y)) for p in phi],'psi':[enc(p,(q,v)) for p in psi],'G':[enc(p,(q,v)) for p in G],'V':enc(V,(q,v)),'W':enc(W,(x,y)),'L':enc(L,(q,v)),'R':enc(R,(x,y)),'claim':'STRICT_DECAY'}
            if not verify(t,c):c['claim']='NONINCREASING'
            if verify(t,c):return {'status':'VERIFIED_LOCAL','certificate':c,'method':method,'trace':trace,'global_regularity':'UNKNOWN'}
    return {'status':'UNKNOWN','certificate':None,'trace':trace,'global_regularity':'UNKNOWN'}
