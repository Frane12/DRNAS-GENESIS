#!/usr/bin/env python3
"""Research-only exact arithmetic/symbolic tests. No continuum theorem certificate."""
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import json, sys
import sympy as S

x,y,z=S.symbols('x y z', real=True)
a,b,c,s,nu=S.symbols('a b c s nu', positive=True)
xyz=(x,y,z); zero={v:0 for v in xyz}
def curl(v):
    return S.Matrix([S.diff(v[2],y)-S.diff(v[1],z), S.diff(v[0],z)-S.diff(v[2],x), S.diff(v[1],x)-S.diff(v[0],y)])
def div(v): return S.simplify(sum(S.diff(v[i],xyz[i]) for i in range(3)))
def lap(v): return v.applyfunc(lambda q: sum(S.diff(q,j,2) for j in xyz))
def require(ok,msg):
    if not ok: raise AssertionError(msg)

def symbolic():
    g=S.exp(-b*(x*x+y*y)-c*z*z); f=S.exp(-x*x-y*y-z*z)
    U=a*S.Matrix([-y,x,0])*g
    V=curl(s*S.Matrix([-y*z,x*z,0])*f/2)
    u=U+V; w=curl(u)
    require(div(u)==0,'divergence'); require(u.subs(zero)==S.zeros(3,1),'center velocity')
    require(w.subs(zero)==S.Matrix([0,0,2*a]),'center vorticity')
    rate=S.factor(((u.jacobian(xyz)*w-w.jacobian(xyz)*u+nu*lap(w))[2]).subs(zero))
    require(S.simplify(rate-2*a*(s-nu*(8*b+2*c)))==0,'initial rate')
    # Normalized moments of exp(-2|x|^2); common positive factor J=(pi/2)^(3/2).
    def moment(p):
        acc=0
        for powers,coef in S.Poly(S.expand(p),*xyz).terms():
            v=coef
            for n in powers:
                if n%2: v=0; break
                v*=S.factorial2(n-1)/S.Integer(4)**(n//2)
            acc+=v
        return S.simplify(acc)
    P=S.Matrix([-y,x,0]); A=moment(P.dot(P)); B=sum(moment((P.diff(j)-2*j*P).dot(P.diff(j)-2*j*P)) for j in xyz)
    require(A==S.Rational(1,2) and B==S.Rational(5,2),'Gaussian moments')
    # h'=-2 nu B/(A h). d_t omega_z(0)=8 nu B/(A h^4); Delta omega_z=-20/h^4.
    require(8*B/A+20==60,'nonzero full vorticity residual')
    r,R=S.symbols('r R', positive=True)
    require(S.integrate(4*r*r/R**4*2*S.pi*r,(r,0,R))==2*S.pi,'cutoff constant')
    return {'rate':str(rate),'A_over_J':str(A),'B_over_J':str(B),'critical_residual_coefficient':60,'cutoff_gradient_norm_squared':'2*pi'}

def fixtures(out):
    signs=0; power=0; growth=0
    for k,i,j,n,m in product(range(1,9),range(1,5),range(1,5),range(1,5),range(-2,3)):
        h=Q(1,k); b=Q(i)/h**2; c=Q(j)/h**2; nu=Q(n,7)
        d=nu*(8*b+2*c); strain=d*(1+Q(m,4)); rate=strain-d
        require((rate>0)==(m>0) and (rate==0)==(m==0),'sign boundary'); signs+=1; growth+=rate>0
    for alpha,beta in product((Q(i,16) for i in range(1,33)),(Q(i,16) for i in range(-16,17))):
        exponent=2*beta-alpha
        require((exponent<=-1)==(alpha>=1+2*beta),'integrability boundary'); power+=1
    # Finite search: select k (inverse axial scale) and independent positive strain s.
    # Query whether positive rate is possible with a threshold cap, using table encoding.
    # This is deliberately finite and not a PDE solver or universal proof.
    ks=list(range(4,17)); ss=list(range(1,261)); groups=[list(range(1,len(ks)+1)),list(range(len(ks)+1,len(ks)+len(ss)+1))]
    for tag,cap,expected in [('growth',None,'SAT'),('capped',Q(1),'UNSAT')]:
        clauses=[]
        for g in groups:
            clauses.append(g); clauses.extend([-i,-j] for i,j in combinations(g,2))
        witnesses=0
        for ki,k in enumerate(ks):
            for si,s in enumerate(ss):
                d=8+2*k*k
                allowed=s>d and (cap is None or s<=cap*d)
                if allowed: witnesses+=1
                else: clauses.append([-groups[0][ki],-groups[1][si]])
        require((witnesses>0)==(expected=='SAT'),'finite truth table')
        cnf='p cnf %d %d\n'%(sum(map(len,groups)),len(clauses))+''.join(' '.join(map(str,row))+' 0\n' for row in clauses)
        task={'schema_version':'1.0','action':'execute','user_message':'Finite Z-collapse sign search','summary':'Finite parameter grid only','assumptions':['No continuum inference'], 'task':{'kind':'core','source_text':cnf}}
        (out/(tag+'.json')).write_text(json.dumps(task))
        (out/(tag+'.cnf')).write_text(cnf)
        print(json.dumps({'query':tag,'expected':expected,'witnesses':witnesses,'variables':sum(map(len,groups)),'clauses':len(clauses)}))
    return {'sign_fixtures':signs,'positive_rate_fixtures':growth,'power_fixtures':power}

if __name__=='__main__':
    out=Path(sys.argv[1] if len(sys.argv)>1 else 'runs/z-collapse01'); out.mkdir(parents=True,exist_ok=True)
    result={'symbolic':symbolic(), 'fixtures':fixtures(out), 'scope':'exact symbolic identities and finite arithmetic fixtures; no PDE trajectory', 'native_CORE':'NOT_RUN_BY_THIS_SCRIPT','analytic_review':'PENDING','universal_regularity':'UNKNOWN'}
    (out/'summary.json').write_text(json.dumps(result,indent=2)); print(json.dumps(result))
