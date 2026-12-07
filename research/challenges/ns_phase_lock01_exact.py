#!/usr/bin/env python3
"""PHASE-LOCK01: exact initial-state and weight audit, not a global proof."""
import argparse
import json
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import sympy as s

def require(ok, message):
    if not ok:
        raise AssertionError(message)

def weights():
    r=s.symbols('r', positive=True)
    W1=s.erf(r/2)/r
    W2=1/(2+r*r)
    L=lambda w:s.diff(w,r,2)+(2/r+r/2)*s.diff(w,r)+w/2
    require(s.simplify(L(W1))==0,"W1 adjoint residual")
    require(s.factor(L(W2)+W2*(s.Rational(1,4)+(r*r-6)**2/(4*(r*r+2)**2)))==0,"W2 residual")
    # gamma=R/(2H2), chi=F_+/sqrt(R A); Young inequality.
    h,c,g,a=s.symbols('h c g a', nonnegative=True)
    require(s.expand((h/2-s.sqrt(2*g*a)*c)**2-(h*h/4+2*g*a*c*c-h*s.sqrt(2*g*a)*c))==0,"Young square")

def profile(k, N=128):
    # q=|x|^2, m=cos(theta). A=diag(-1/2,-1/2,1).
    x,y,z,q,m=s.symbols('x y z q m', real=True)
    X=s.Matrix([x,y,z]); A=s.diag(-s.Rational(1,2),-s.Rational(1,2),1)
    Q=X.dot(X); h=X.dot(A*X); b=(1-q)**k
    f=b+2*q*s.diff(b,q)/3; g=-2*s.diff(b,q)/3
    u=f.subs(q,Q)*A*X+g.subs(q,Q)*h*X
    G=f.subs(q,Q)*A+2*s.diff(f,q).subs(q,Q)*(A*X)*X.T+g.subs(q,Q)*(h*s.eye(3)+2*X*(A*X).T)+2*s.diff(g,q).subs(q,Q)*h*X*X.T
    require(s.expand(s.trace(G))==0,"divergence")
    require(all(s.expand(v)==0 for v in G-u.jacobian(X)),"gradient transcription")
    require(s.expand(X.dot(u)-b.subs(q,Q)*h)==0,"radial component")
    # Extension by zero: u is C^(k-2), H^(k-1); not claimed C-infinity.
    # Mollification provides C-infinity compact approximants, preserving strict flux sign.
    def angular(expr):
        p=s.Poly(s.expand(expr.subs(y,0)),x,z)
        require(all(i%2==0 and j%2==0 for (i,j),c in p.terms()),"axisymmetric even reduction")
        return s.expand(sum(c*q**((i+j)//2)*(1-m*m)**(i//2)*m**j for (i,j),c in p.terms()))
    P2=(3*m*m-1)/2
    def leg2(expr):
        p=s.Poly(s.expand(expr*P2),m)
        return s.factor(sum(c*s.Rational(5,i+1) for (i,),c in p.terms() if i%2==0))
    def integral3(expr):
        p=s.Poly(angular(expr),m)
        mean=s.Poly(s.expand(sum(c/s.Integer(i+1) for (i,),c in p.terms() if i%2==0)),q)
        return F(sum(c/s.Integer(2*i+3) for (i,),c in mean.terms())) # /4pi
    # Pressure source -Delta p = tr((grad u)^2). Only l=2 enters exact flux.
    source=leg2(angular(s.trace(G*G))); kinetic=leg2(angular(u.dot(u)/2))
    p2=0
    for (j,),c in s.Poly(source,q).terms():
        require(j>=1,"regular l=2 source")
        p2+=c*(q**(j+1)/s.Integer(2*j+5)+q*(1-q**j)/s.Integer(2*j))/5
    require(s.expand(-(4*q*s.diff(p2,q,2)+6*s.diff(p2,q)-6*p2/q)-source)==0,"Poisson radial equation")
    require(s.expand(p2).subs(q,0)==0,"pressure center")
    require(s.simplify(2*s.diff(p2,q).subs(q,1)+3*p2.subs(q,1))==0,"decaying exterior matching")
    poly=s.Poly(s.expand(b*(p2+kinetic)),q)
    coeff=[F(c) for c in reversed(poly.all_coeffs())]
    def moment(j):return sum(c/F(2*(j+i)+5) for i,c in enumerate(coeff))
    # F/(4pi/5) = int_0^1 W'(r) b(r^2) r^3 B2(r^2) dr.
    # W1' = -r/(2 sqrt(pi)) sum (-1)^j (r^2/4)^j/(j!(2j+3)).
    # W2' = -r/2 sum (-1)^j (j+1)(r^2/2)^j.
    # Uniform alternating remainder bounds on 0<=r<=1, N>=2.
    v1=-sum(F((-1)**j,2*4**j*factorial(j)*(2*j+3))*moment(j) for j in range(N))
    v2=-sum(F((-1)**j*(j+1),2**(j+1))*moment(j) for j in range(N))
    norm=sum(abs(c) for c in coeff)
    err1=norm*F(1,2*4**N*factorial(N)*(2*N+3))
    err2=norm*F(N+1,2**(N+1))
    # 3.14<pi<22/7 implies 1.772<sqrt(pi)<1.773.
    sqlo,sqhi=F(1772,1000),F(1773,1000)
    require(sqlo*sqlo<F(157,50) and sqhi*sqhi>F(22,7),"pi enclosure")
    iv1=[v/sq for v in (v1-err1,v1+err1) for sq in (sqlo,sqhi)]
    low=min(iv1)+v2-err2; high=max(iv1)+v2+err2
    vals=[v*4*pi/5 for v in (low,high) for pi in (F(157,50),F(22,7))]
    lo,hi=min(vals),max(vals)
    require(lo<=hi and not lo<=0<=hi,"strict flux sign")
    L2=integral3(u.dot(u)); grad2=integral3(sum(a*a for a in G))
    require(L2>0 and grad2>0,"finite nonzero energy")
    # W<=3/2 and -LW2<=5/4, so J + damping <= 4pi(3/2 grad2+5/8 L2).
    loss=4*F(22,7)*(F(3,2)*grad2+F(5,8)*L2)
    positive_lower=min(abs(lo),abs(hi))
    amp=2*(loss//positive_lower+1)
    # Choose sign for positive initial flux. Cubic dominates quadratic at sufficiently large amplitude.
    require(amp**3*positive_lower>amp**2*loss,"initial growth stress")
    return dict(k=k,scope="R3_INITIAL_STATE_ONLY",regularity="C^%d compact, smooth mollification by continuity"%(k-2),
        source_l2=str(s.factor(source)),bernoulli_l2=str(s.factor(p2+kinetic)),
        flux_interval=[str(lo),str(hi)],flux_decimal=[float(lo),float(hi)],
        reversed_flux_interval=[str(-hi),str(-lo)],energy_over_4pi=str(L2/2),
        gradient_norm_squared_over_4pi=str(grad2),positive_flux_sign=1 if lo>0 else -1,
        sufficient_amplitude_for_initial_H_growth=int(amp),loss_upper=str(loss),
        PDE_trajectory_computed=False,universal_regularity="UNKNOWN")

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    weights()
    rows=[profile(k) for k in (6,7,8)]
    require(all(row["scope"]=="R3_INITIAL_STATE_ONLY" for row in rows),"scope")
    summary=dict(status="PASS",weights="SYMBOLIC_IDENTITIES_PASS",profiles=len(rows),
        pressure="exact l=2 whole-space Poisson mode; no imposed pressure",
        arithmetic="exact rational alternating remainder enclosures",
        negative_control="strict positive flux possible; sign flips under u -> -u",
        claim="initial-state obstruction only, not a time-evolution counterexample",
        independent_review="PENDING",universal_regularity="UNKNOWN",rows=rows)
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print("NS_PHASE_LOCK01_EXACT",json.dumps(summary,sort_keys=True))

if __name__=="__main__":main()
