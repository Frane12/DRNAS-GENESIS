"""New reflected square guards; checked with rational arithmetic and existing engines."""
import argparse,json,sys
from fractions import Fraction as Q
from pathlib import Path
import sympy as sp

def local():
    nu,p,x=sp.symbols('nu p x',real=True,nonzero=True)
    square=-6*nu*(x-p/(4*nu))**2+3*p**2/(8*nu)
    assert sp.cancel(square-(-6*nu*x*x+3*x*p))==0
    assert (square.subs(x,p/(4*nu))-3*p*p/(8*nu)).simplify()==0
    assert Q(3,8)-Q(3,9)>0
    return dict(reflection_residual='3 p^2/(8 nu)',exact=True,
                too_small_residual_counterexample={'nu':1,'p':1,'x':'1/4','required':'3/8','wrong_candidate':'1/3'})

def physical_seed():
    x,y,z=sp.symbols('x y z',real=True);coords=(x,y,z);e=sp.Rational(1,2)
    u=sp.Matrix([sp.sin(z)+e*sp.cos(y),sp.cos(z)+sp.sin(x),sp.cos(x)+e*sp.sin(x+y)])
    J=u.jacobian(coords); S=(J+J.T)/2
    w=sp.Matrix([J[2,1]-J[1,2],J[0,2]-J[2,0],J[1,0]-J[0,1]])
    p=-e*sp.sin(y)*sp.cos(x)+2*e*sp.cos(x+y)*(sp.cos(z)-sp.sin(z))/3-sp.sin(x)*sp.cos(z)
    lap=lambda f:sum(sp.diff(f,v,2) for v in coords)
    assert sp.trace(J)==0
    assert sp.trigsimp(sp.expand_trig(-lap(p)-sp.trace(J*J)))==0
    at={x:0,y:0,z:0};w0=w.subs(at);S0=S.subs(at);s=w0.dot(w0);alpha=w0.dot(S0*w0)/s
    Hp=sp.hessian(p,coords).subs(at);q=-w0.dot(Hp*w0)
    A=w.jacobian(coords).subs(at);lh=u.applyfunc(lap).subs(at);pg=sp.Matrix([sp.diff(p,v).subs(at) for v in coords])
    hess=0
    for j in range(3):
        dw=A[:,j];dS=S.diff(coords[j]).subs(at);s1=2*w0.dot(dw);s2=2*dw.dot(dw)
        q1=2*dw.dot(S0*w0)+w0.dot(dS*w0);q2=2*dw.dot(S0*dw)+4*dw.dot(dS*w0)
        hess+=6*alpha*(q1-alpha*s1)**2/s+3*alpha**2*q2-2*alpha**3*s2
    pair=s*(sum(v*v for v in S0)-s/2)/2+w0.cross(lh).dot(pg)
    contraction=lambda x,y:sum(a*b for a,b in zip(x,y))
    tensor=-2*contraction(S0,A*A.T)+4*contraction(S0,A*A)
    raw=2*w.applyfunc(lap).subs(at).dot(S0*w0)+w0.dot(S.applyfunc(lap).subs(at)*w0)
    assert (alpha,s,q,hess,pair,tensor,raw)==tuple(map(sp.Rational,['5/6','3/2','2/3','-85/32','1/3','7/2','-19/4']))
    # This is a true solenoidal pressure-bearing instantaneous periodic field,
    # not a sign statement for the complete integrated residual.
    return dict(alpha=str(alpha),omega2=str(s),pressure_density=str(q),joint_hessian_density=str(hess),
                pressure_common_base=str(pair),visc_tensor_density=str(tensor),raw_visc_production_density=str(raw),
                scope='Exact periodic same-state local control, not an integral or continuum sign verdict')

def weighted_flux_control():
    x,y,z=sp.symbols('x y z',real=True);c=(x,y,z)
    u=sp.Matrix([sp.sin(z),sp.cos(z)+sp.sin(x),sp.cos(x)])
    g=u.jacobian(c);S=(g+g.T)/2
    w=sp.Matrix([g[2,1]-g[1,2],g[0,2]-g[2,0],g[1,0]-g[0,1]])
    A=w.jacobian(c);L=u.applyfunc(lambda f:sum(sp.diff(f,t,2) for t in c))
    phi=1+sp.sin(x)+sp.cos(y+z);dphi=sp.Matrix([sp.diff(phi,t) for t in c])
    s=w.dot(w);p=-s/2;dp=sp.Matrix([sp.diff(p,t) for t in c]);Hp=sp.hessian(p,c)
    div=lambda v:sum(sp.diff(v[i],c[i]) for i in range(3))
    mixed=sum(phi*A[i,j]*sp.diff(S[i,k],c[j])*w[k] for i in range(3) for j in range(3) for k in range(3))
    rhs=div(phi*A*S*w-phi*s*L/4)-dphi.dot(A*S*w)-phi*sum(S[j,k]*A[i,j]*A[k,i] for i in range(3) for j in range(3) for k in range(3))+s*dphi.dot(L)/4
    assert sp.trigsimp(sp.expand(mixed-rhs))==0
    rhs=div(-phi*w*w.dot(dp)+phi*s*dp/2)+dphi.dot(w)*w.dot(dp)-s*dphi.dot(dp)/2-phi*s*sum(sp.diff(p,t,2) for t in c)/2+phi*w.cross(L).dot(dp)
    assert sp.trigsimp(sp.expand(-phi*w.dot(Hp*w)-rhs))==0
    nu=sp.symbols('nu',positive=True)
    b,z,x=[sp.Matrix(sp.symbols(y,real=True)) for y in ('b0:3','z0:3','x0:3')]
    offset=b+z/(2*nu)
    assert sp.expand(-6*nu*(x-offset/2).dot(x-offset/2)+sp.Rational(3,2)*nu*offset.dot(offset)+6*nu*x.dot(x)-6*nu*x.dot(b)-3*x.dot(z))==0
    return dict(mixed_hess_flux='weighted symbolic identity PASS',pressure_hess_flux='weighted symbolic identity PASS',coupled_vector_square='exact polynomial PASS')

def remote():
    x,y,z=sp.symbols('x y z',real=True);c=(x,y,z)
    u=sp.Matrix([-x/2-y/2+y*y/2,x/2-y/2,z]);g=u.jacobian(c);o={x:0,y:0,z:0}
    assert sp.trace(g)==0
    S=(g+g.T).subs(o)/2
    w=sp.Matrix([g[2,1]-g[1,2],g[0,2]-g[2,0],g[1,0]-g[0,1]]).subs(o)
    L=u.applyfunc(lambda a:sum(sp.diff(a,t,2) for t in c))
    assert w.cross(L)==sp.Matrix([0,1,0]) and w.dot(S*w)==1
    R=sp.symbols('R',positive=True);T1,T3=sp.symbols('T1 T3',positive=True)
    fac=(x*x+y*y+z*z)**(-sp.Rational(1,2))
    def derivative(i,k):
        return sp.diff(fac,c[i],2,c[1]).subs({x:0,y:k*R,z:0}).simplify()
    plus=(T1*derivative(0,-1)+T3*derivative(2,-1)).simplify()
    minus=(T1*derivative(0,1)+T3*derivative(2,1)).simplify()
    assert sp.simplify(plus+3*(T1+T3)/R**4)==0 and sp.simplify(minus+plus)==0
    return dict(local_jet='omega cross Delta u=e_y',Newtonian_third_derivative='leading +/-3 trace(T)/(4 pi R^4)',
                scope='exact kernel sign; analytic compact localization is in README, not a local sign verdict for an integral')

def run(root,out):
    sys.path.insert(0,str(root))
    from common import nhc
    import genesis,nemesis
    from finite import query
    nu=sp.symbols('nu',positive=True)
    # Reconstruct the two-dimensional monomial elimination separately from numeric trials.
    source=[dict(A=1,B=-1,C=6*nu),dict(B=1,XP=-3)]
    rr=[{(k,0,0):v for k,v in x.items()} for x in source]
    eng=genesis.Engine(rr,['A','C','XP'],axes=(),max_order=0,budget=1000)
    rel,_=eng.discover();assert rel and genesis.verify(rr,rel)
    coeff=rel.row;den=coeff[('A',0,0)]
    assert {k[0]:sp.cancel(v/den) for k,v in coeff.items()}==dict(A=1,C=6*nu,XP=-3)
    task=dict(kind='nonnegative',n=1,box=[['0','1']],polynomial=[['1/3',[0]],['-3',[1]],['6',[2]]])
    cert,_,_=nemesis.challenge('reasoning',task,budget=128,seconds=1)
    assert cert and cert['status']=='CERTIFIED_COUNTEREXAMPLE'
    chk=nhc.assess('reasoning',task,[cert],seconds=4)
    assert chk['status']=='PASS'
    vals=[Q(j,16) for j in range(17)]
    bad=[Q(1,3)-3*x+6*x*x<0 for x in vals]
    good=[Q(3,8)-3*x+6*x*x<0 for x in vals]
    a=query(out,'bad_pressure_slack',bad,[True]*len(vals),'Algebraic reflected-square finite grid; wrong slack')
    b=query(out,'correct_pressure_slack_violation',good,[True]*len(vals),'Algebraic reflected-square finite grid; exact slack')
    assert [r['core']['status'] for r in (a,b)]==['SAT','UNSAT']
    return dict(genesis='reflected pair monomial coefficients reconstructed and verified',
                nemesis=cert,nhc='PASS',core_ns_sat=[dict(name=r['name'],core=r['core']['status'],NS_SAT=r['DRNAS_SAT']) for r in (a,b)])
def main():
    p=argparse.ArgumentParser();p.add_argument('--engine',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    a.out.mkdir()
    r=dict(scope='FINITE ALGEBRAIC SQUARE-GUARDS; WEIGHTED D-CLOCK CONTINUUM ESTIMATE UNKNOWN',local=local(),
           orchestra=run(a.engine.resolve(),a.out),pressure_bearing_seed=physical_seed(),weighted_flux=weighted_flux_control(),remote=remote())
    (a.out/'report.json').write_text(json.dumps(r,indent=2,default=str)+'\n')
    print('Exact reflected square and finite DRNAS orchestra PASS')
if __name__=='__main__':main()

