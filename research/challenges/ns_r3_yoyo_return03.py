"""YOYO RETURN03: symbolic/rational arithmetic and optional initial-field quadrature.
No trajectory, native SAT, or independent PDE proof.
"""
import argparse
import json
from fractions import Fraction as F
from itertools import product
import sympy as s

x,y,z=s.symbols('x y z',real=True)
X=s.Matrix([x,y,z]); vs=(x,y,z)
P=-s.Matrix([x*(1-z*z)-2*y,y*(1-z*z)+2*x,z*(x*x+y*y-2)])
J=P.jacobian(X)-P*X.T; S=(J+J.T)/2
W=s.Matrix([J[2,1]-J[1,2],J[0,2]-J[2,0],J[1,0]-J[0,1]])
Q=s.expand(W.dot(W)); N=s.expand(W.dot(S*W))
H=s.expand(sum(Q*W.diff(t).dot(W.diff(t))-W.dot(W.diff(t))**2 for t in vs))

def moment(poly):
    return s.simplify(sum(c*s.prod(s.factorial2(k-1)/2**(k//2) if k else 1 for k in ks) for ks,c in s.Poly(poly,*vs).terms() if all(k%2==0 for k in ks)))

def bounds(poly,r):
    p=s.Poly(poly,*vs); a=p.coeff_monomial(1)
    e=sum(abs(c)*r**sum(k) for k,c in p.terms() if any(k))
    return a-e,a+e

def exact():
    assert s.expand(s.trace(J))==0
    U=moment(P.dot(P)); Y=moment(Q)
    assert (U,Y)==(s.Rational(23,4),s.Rational(143,8))
    r=s.Rational(1,8); ql,qu=bounds(Q,r); nl,_=bounds(N,r); _,hu=bounds(H,r)
    elo=1-3*r*r/2
    assert ql>0 and elo**2*ql>9 and elo*nl/qu>=s.Rational(7,4) and hu/ql**2<=s.Rational(1,4)
    # for mu<=1: m>=3, V>=3/2, R>=9/256, P1>=9/128; Y<143 since pi<4.
    R0=F(9,256); P0=F(9,128); Yupper=F(143)
    rho0=3*R0/Yupper; q20=9*P0**2*R0/Yupper**3
    assert rho0==F(27,36608) and q20>0
    # Holder exponents: (Vm)^a(V^2)^b(m^6)^c = V m^2, a+b+c=1.
    a,b,c=F(1,2),F(1,4),F(1,4)
    assert a+2*b==1 and a+6*c==2 and a+b+c==1
    assert s.simplify(2*s.Rational(27,256)*16/(27*s.pi**4))==1/(8*s.pi**4)
    # algebraic Young maximum with d=z^4: 27-256*(z^3-z^4) >=0.
    t=s.symbols('t',real=True)
    assert s.expand(27-256*(t**3-t**4)-(4*t-3)**2*(16*t*t+8*t+3))==0
    # Discrete nonnegative fields: P1^2<=RY; weighted Holder fourth power.
    cases=0
    for v1,v2,m1,m2 in product(range(4),repeat=4):
        v=[F(v1),F(v2)]; m=[F(m1),F(m2)]
        R=sum(a*a for a in v); Yd=sum(a*a for a in m)
        P1=sum(a*b for a,b in zip(v,m)); P2=sum(a*b*b for a,b in zip(v,m)); M6=sum(a**6 for a in m)
        assert P1**2<=R*Yd and P2**4<=P1**2*R*M6
        cases+=1
    # Scalar obstruction: t=1-s^4, Y=100/s^3, q=s, U=1+800s, nu=1.
    # Use pi^4<100; actual bound Y'<=q^2 Y^3/(72 pi^4).
    scalar=0
    for d in (1,2,4,8,16,32,64,128):
        h=F(1,d); Yd=100/h**3; Ud=1+800*h; q=h
        Ydot=75/h**7; Udot=-200/h**3
        assert Udot==-2*Yd and 0<q<=1 and Ydot<=q*q*Yd**3/F(7200)
        assert q*q*Yd==100/h and F(800,3)*(1-h**3)>=0
        scalar+=1
    # Fixed-energy scaling u_b=b^(3/2)w(bx) with b=l^2.
    scaling=0
    for l in map(F,(1,2,4,8,16,32,64,128)):
        b=l*l; amp=l**3; rate=l**5; vol=b**-3
        assert amp**2*vol==1 and rate**2*vol==b*b
        assert (rate**2*vol)**3==(b*b)**3  # dimensionless q invariant at equal reference viscosity
        scaling+=1
    # Doubling cycle: C/Y_j-C/Y_{j+1}=C/(2Y_j).
    cycles=0
    for j,k in product(range(16),range(1,9)):
        Yj=F(2)**j; r2=F(k,8); C=F(144)
        cost=C/(2*Yj*r2)
        assert r2*cost==C/Yj-C/(2*Yj)
        cycles+=1
    return dict(arithmetic='PASS',holder_fixtures=cases,scalar_fixtures=scalar,scaling_fixtures=scaling,cycle_fixtures=cycles,rho_lower=str(rho0),q_squared_lower=str(q20),U_ref_over_pi32=str(U),Y_ref_over_pi32=str(Y),scope='CONDITIONAL_PDE_AND_INITIAL_FIELD',trajectory='NOT_COMPUTED',native_new_decision='NOT_RUN',universal_regularity='UNKNOWN')

def quadrature(n,L):
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    nodes,weights=leggauss(n); nodes=(nodes+1)*L/2; weights=weights*L/2
    rr,zz=np.meshgrid(nodes,nodes,indexing='ij'); ww=4*np.pi*rr*weights[:,None]*weights[None,:]
    q,nn,h=[s.lambdify((x,z),p.subs(y,0),'numpy')(rr,zz) for p in (Q,N,H)]
    # quadrature avoids zeros on nodes; use analytic positivity convention.
    q=np.maximum(q,0); exp=np.exp(-(rr*rr+zz*zz)/2); m=exp*np.sqrt(q)
    sigma=np.divide(exp*nn,q,out=np.zeros_like(q),where=q>0)
    geom=np.divide(np.maximum(h,0),q*q,out=np.zeros_like(q),where=q>0)
    Yd=143/8*np.pi**1.5
    rows=[]
    for mu in (1,.5,.25,.125,.0625,.03125,0):
        V=np.maximum(sigma-mu*geom,0); R=np.sum(ww*V*V); P1=np.sum(ww*m*V)
        rho=3*R/Yd; chi=P1/np.sqrt(R*Yd) if R else 0
        rows.append(dict(mu=mu,rho=float(rho),chi=float(chi),q=float(rho*chi)))
    return dict(n=n,L=L,Y_rel_error=float(np.sum(ww*m*m)/Yd-1),rows=rows,scope='UNCERTIFIED_INITIAL_FIELD_QUADRATURE')

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--quadrature',action='store_true'); a=p.parse_args()
    print(json.dumps(exact(),sort_keys=True))
    if a.quadrature:
        for n,L in ((96,7),(192,8),(384,10)):
            print(json.dumps(quadrature(n,L),sort_keys=True))
