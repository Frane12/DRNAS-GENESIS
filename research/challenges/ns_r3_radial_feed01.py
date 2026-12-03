#!/usr/bin/env python3
"""Exact identity/obstruction audit; no PDE trajectory or universal proof."""
from fractions import Fraction as F
from itertools import product
import argparse, json, math
import sympy as s


def run():
    r,t,nu=s.symbols('r t nu',positive=True)
    w=s.Function('w')(r,t); K=r**3*w
    assert s.simplify((s.diff(K,r,2)-2/r*s.diff(K,r))/r**3-s.diff(w,r,2)-4/r*s.diff(w,r))==0
    heat=0
    for a,b,c in product(range(-2,3),repeat=3):
        w=a+b*r**2+c*r**4;K=r**3*w
        assert s.expand(s.diff(K,r,2)-2/r*s.diff(K,r)-r**3*(s.diff(w,r,2)+4/r*s.diff(w,r)))==0
        heat+=1
    z=s.symbols('z',real=True)
    phi=1-10*z**3+15*z**4-6*z**5
    assert s.factor(s.diff(phi,z))==-30*z**2*(z-1)**2
    assert all(s.diff(phi,z,j).subs(z,x)==0 for j in (1,2) for x in (0,1))
    assert phi.subs(z,0)==1 and phi.subs(z,1)==0
    cutoff=0
    for j in range(257):
        q=F(j,256);v=q*(1-q)
        assert 0<=v<=F(1,4) and 3600*v*v*(1-4*v)<=F(100,3)<36
        cutoff+=1
    # Universal trace-free strain plus skew rotation, Gaussian envelope.
    x,y,z,R=s.symbols('x y z R',real=True); X=s.Matrix([x,y,z]); q=X.dot(X)
    a,b,c,d,e,l,m,n=s.symbols('a b c d e l m n',real=True)
    S=s.Matrix([[a,b,c],[b,d,e],[c,e,-a-d]])
    W=s.Matrix([[0,-l,m],[l,0,-n],[-m,n,0]])
    V=(1-q/(3*R**2))*S*X+X.dot(S*X)*X/(3*R**2)+W*X
    assert s.simplify(sum(s.diff(V[i],X[i])-X[i]/R**2*V[i] for i in range(3)))==0
    assert s.simplify(X.dot(V)-X.dot(S*X))==0
    sigma=s.trace(S*S); omega=s.trace(W.T*W)
    def dfact(k): return math.prod(range(k,0,-2))
    def sph(poly):
        out=0
        for ex,c0 in s.Poly(s.expand(poly),x,y,z).terms():
            if any(j%2 for j in ex): continue
            out+=c0*s.Rational(math.prod(dfact(j-1) for j in ex),dfact(sum(ex)+1))
        return s.expand(out)
    A=sph(X.dot(S*X)**2)
    Bs=sph((S*X).dot(S*X))-A
    Bw=sph((W*X).dot(W*X))
    cross=sph((S*X).dot(W*X))
    assert s.expand(A-2*sigma/15)==0 and s.expand(Bs-sigma/5)==0
    assert s.expand(Bw-omega/3)==0 and cross==0
    h=s.symbols('h',positive=True)
    cp=s.integrate(s.exp(-h)*(s.Rational(4,15)-s.Rational(1,5)*(1-h/3)**2),(h,0,s.oo))/2
    ce=s.integrate(h**s.Rational(3,2)*s.exp(-h)*(s.Rational(2,15)+s.Rational(1,5)*(1-h/3)**2),(h,0,s.oo))/s.sqrt(s.pi)
    assert cp==s.Rational(7,90) and s.simplify(ce-s.Rational(7,48))==0
    assert s.integrate(s.exp(-h)*(-s.Rational(1,3)),(h,0,s.oo))/2==-s.Rational(1,6)
    assert s.integrate(h**s.Rational(3,2)*s.exp(-h)/3,(h,0,s.oo))/s.sqrt(s.pi)==s.Rational(1,4)
    # p(0)/R^2 = 7 sigma/90 - omega/6; E/(pi^(3/2) R^5)=7 sigma/48 + omega/4.
    signs={'negative':0,'zero':0,'positive':0}; conc=0
    for sig,rot,rad in product(map(F,(0,1,2,15,30)),map(F,(0,F(7,15),F(14,15),7,14,30)),map(F,(F(1,8),1,8))):
        if sig+rot==0: continue
        p=rad**2*(7*sig/90-rot/6)
        en=rad**5*(7*sig/48+rot/4)
        assert en>0 and (p<0)==(15*rot>7*sig) and (p==0)==(15*rot==7*sig)
        signs['negative' if p<0 else 'positive' if p>0 else 'zero']+=1
        # fixed-energy concentration factor b^2, so amplitude b^3 and radius b^-2.
        for b0 in (F(2),F(4),F(8)):
            rn=rad/b0**2; sn=sig*b0**10; on=rot*b0**10
            assert rn**5*(7*sn/48+on/4)==en
            assert rn**2*(7*sn/90-on/6)==b0**6*p
            conc+=1
    # Uniform-ball Newton potential: interior Hessian = -I/(4*pi*R^3),
    # exterior eigenvalues proportional to (-1,-1,2)/r^3.
    # Rational dimensionless kernel audit: (4*pi*R^3) v^T H v >= -|v|^2.
    kernel=0
    for vr,vt1,vt2,z0 in product(range(-2,3),range(-2,3),range(-2,3),map(F,(1,F(1,2),F(1,8)))):
        q=vr*vr+vt1*vt1+vt2*vt2
        assert -q<=z0*(2*vr*vr-vt1*vt1-vt2*vt2)<=2*q
        kernel+=1
    # Manufactured scalar local-energy ledger (NOT a solenoidal velocity/PDE solution).
    tau=s.symbols('tau',positive=True)
    K=s.sqrt(tau)*r**3/(r*r+tau)**s.Rational(3,2)
    D=r**3/(2*s.sqrt(tau)*(r*r+tau)**s.Rational(3,2))
    flux=-K*(15*tau/(r*r+tau)**2+s.Rational(3,2)/(r*r+tau))
    assert s.simplify(s.diff(K,r,2)-2/r*s.diff(K,r)-D+s.diff(K,tau)-flux)==0
    assert s.limit(K,r,s.oo)==s.sqrt(tau) and s.limit(D,r,s.oo)==1/(2*s.sqrt(tau))
    assert s.limit(flux,r,s.oo)==0 and s.simplify(s.diff(s.sqrt(tau),tau)-s.limit(D,r,s.oo))==0
    ckn=s.integrate(1/(2*s.sqrt(tau)*(1+tau)**s.Rational(3,2)),(tau,0,1))
    assert ckn==s.sqrt(2)/2
    assert s.simplify(((-flux/K).subs(r,s.sqrt(tau)))-s.Rational(9,2)/tau)==0
    # Earlier shrinking rotation: exact global energy law does not imply local balance.
    R2=s.Integer(10)
    # Laplacian V=(q/R2^2-5/R2)V; shrinking derivative=(1-q/(2 R2))V.
    q=s.symbols('q',real=True)
    defect=s.expand(1-q/(2*R2)-(q/R2**2-5/R2))
    assert defect==s.Rational(3,2)-3*q/50 and defect.subs(q,1)==s.Rational(36,25)
    assert s.Rational(5,2)/R2==s.Rational(1,4) # ||grad V||^2/||V||^2
    # Critical energy budget r, though its dyadic sum is finite.
    for N in range(1,65):
        assert sum(F(1,2**j) for j in range(N))==2*(1-F(1,2**N))
    return dict(status='PASS',radial_heat_fixtures=heat,cutoff_fixtures=cutoff,gaussian_pressure_sign_fixtures=signs,fixed_energy_concentration_fixtures=conc,ball_pressure_kernel_fixtures=kernel,dyadic_budget_fixtures=64,scalar_dissipation_limit=str(ckn),scalar_influx_rate='9/(2*tau) at r=sqrt(tau)',scope='EXACT_IDENTITIES_AND_FINITE_CONTROLS',continuous_R3_source='NOT_RUN',native_new_decision='NOT_RUN',universal_regularity='UNKNOWN')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out');a=p.parse_args()
    result=run();line=json.dumps(result,sort_keys=True)
    print('RADIAL_FEED01_EXACT',line)
    if a.out:
        from pathlib import Path
        path=Path(a.out);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(line+'\n')
