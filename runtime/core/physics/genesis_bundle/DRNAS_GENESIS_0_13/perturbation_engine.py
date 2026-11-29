"""Typed method portfolio. Exact linear stability, spherical horizon diagnostics,
and numerical Floquet diagnostics. Not a nonlinear GR perturbation solver."""
import argparse,json,math,time
from pathlib import Path
from fractions import Fraction as Q
import sympy as s

CATALOG=[
 ('hurwitz','linear','exact','Autonomous real constant matrix; strict exponential stability iff all Hurwitz minors positive.'),
 ('lyapunov','linear','exact','Autonomous real constant matrix; solve A^T P+PA=-I and test P positive definite.'),
 ('symmetric_energy','linear','sufficient','Negative definite symmetric part gives contraction of Euclidean norm.'),
 ('gershgorin','linear','sufficient','All row disks strictly in left half-plane.'),
 ('trace_det','linear','exact','Only 2x2 autonomous real constant matrix.'),
 ('horizon_roots','horizon','exact','Static effective spherical metric f=1-2M/r+C/r^4; algebraic roots only.'),
 ('inner_blueshift','horizon','conditional','Two simple positive roots; exponential inner-horizon blueshift proxy in fixed static geometry.'),
 ('scalar_exterior_energy','horizon','sufficient','Massless minimally coupled test scalar, static exterior, l>=0; nonnegative radial potential outside outer simple root.'),
 ('closed_junction','closed','exact','Closed FLRW dust plus Lambda outer bounce, matched Kottler exterior; junction classification.'),
 ('floquet','periodic','numeric','Prescribed smooth periodic oscillator; two independent integrators, no backreaction.'),
]
def rat(v):
    q=Q(str(v))
    if abs(q)>10000 or q.denominator>10**9:raise ValueError('rational range')
    return s.Rational(q.numerator,q.denominator)
def matrix(t):
    a=t['A'];n=len(a)
    if not 1<=n<=4 or any(len(r)!=n for r in a):raise ValueError('matrix dimension 1..4')
    return s.Matrix([[rat(x) for x in r] for r in a])
def minors(a):return [a[:i,:i].det() for i in range(1,a.rows+1)]
def strings(x):return [str(y) for y in x]
def linear(t):
    A=matrix(t);n=A.rows;c=A.charpoly().all_coeffs();H=s.Matrix(n,n,lambda i,j:c[2*j-i+1] if 0<=2*j-i+1<=n else 0);d=minors(H)
    stable=all(v>0 for v in d)
    sy=minors(-(A+A.T));g=[A[i,i]+sum(abs(A[i,j]) for j in range(n) if j!=i) for i in range(n)]
    # Linear solve with exact rational entries. No positive certificate when solution is nonunique.
    z=s.symbols('p:'+str(n*n));P=s.Matrix(n,n,z);eq=list(A.T*P+P*A+s.eye(n));sol=s.linsolve(eq,z)
    p=None;pm=[]
    if sol is not s.EmptySet:
        v=next(iter(sol));
        if not any(x.free_symbols for x in v):
            p=s.Matrix(n,n,v);pm=minors(p) if p==p.T else []
    l=bool(pm) and all(x>0 for x in pm)
    if l!=stable:raise ArithmeticError('exact methods disagree')
    out={'hurwitz':{'status':'CERTIFIED_STABLE' if stable else 'NOT_HURWITZ','minors':strings(d),'coefficients':strings(c)},'lyapunov':{'status':'CERTIFIED_STABLE' if l else 'NO_POSITIVE_CERTIFICATE','P':None if p is None else [strings(r) for r in p.tolist()],'minors':strings(pm)},'symmetric_energy':{'status':'CERTIFIED_STABLE' if all(x>0 for x in sy) else 'INCONCLUSIVE','minors':strings(sy)},'gershgorin':{'status':'CERTIFIED_STABLE' if all(x<0 for x in g) else 'INCONCLUSIVE','right_edges':strings(g)}}
    if n==2:out['trace_det']={'status':'CERTIFIED_STABLE' if A.trace()<0 and A.det()>0 else 'NOT_HURWITZ','trace':str(A.trace()),'det':str(A.det())}
    return ('CERTIFIED_EXPONENTIALLY_STABLE' if stable else 'NOT_EXPONENTIALLY_STABLE',out)
def horizon(t):
    from junction_engine import classify_junction
    x=classify_junction(dict(t,kind='effective'));M,C=rat(t['M']),rat(t['C']);r=s.symbols('r');p=s.Poly(r**4-2*M*r**3+C,r)
    roots=[(br,n) for br,n in p.intervals(inf=0,eps=s.Rational(1,10**18)) if br[1]>0]
    verdict=x['status'];root_verdict='TWO_HORIZONS' if len(roots)==2 and all(n==1 for _,n in roots) else 'EXTREMAL' if len(roots)==1 and roots[0][1]==2 else 'NO_HORIZONS'
    if verdict!=root_verdict:raise ArithmeticError('root classification disagreement')
    out={'horizon_roots':{'status':verdict,'intervals':[[str(a),str(b),n] for (a,b),n in roots]}}
    if verdict=='TWO_HORIZONS':
        # At a simple root f'= (4r-6M)/r^2; inner < 3M/2 < outer.
        (a,b),_=roots[0];(c,d),_=roots[1];assert b<3*M/2<c
        rr=float((a+b)/2);kap=abs(4*rr-6*float(M))/(2*rr**2)
        out['inner_blueshift']={'status':'CONDITIONAL_GROWTH','kappa_inner_approx':kap,'log10_amplification_at_v_over_M_10':kap*10*float(M)/math.log(10),'scope':'fixed metric; nonzero ingoing perturbation; not a proof of mass inflation'}
        # f>0 outside outer root, f'>0 there because f' zero at (2C/M)^(1/3) inside the two roots.
        # At outer root f'>0; numerator 2M*r^3-4C increases with r.
        out['scalar_exterior_energy']={'status':'NONNEGATIVE_POTENTIAL_CERTIFIED','scope':'test scalar exterior only; V=f*(l*(l+1)/r^2+fprime/r), l>=0; no claim about interior or coupled metric'}
    return verdict,out

def closed(t):
    from junction_engine import classify_junction,verify
    cert=classify_junction(t);verify(t,cert)
    return cert['status'],{'closed_junction':{'status':cert['status'],'certificate':cert,'scope':'outer bounce matching only; not perturbative stability'}}

def periodic(t,seconds):
    import numpy as np
    from scipy.integrate import solve_ivp
    w,e,om=map(lambda k:float(rat(t[k])),('w2','epsilon','omega'))
    if w<=0 or om<=0 or max(w,abs(e),om)>100 or om<0.1:raise ValueError('periodic range')
    T=2*math.pi/om;start=time.monotonic();vals=[]
    def fun(t,y):
        if time.monotonic()-start>seconds:raise TimeoutError('budget')
        return (np.array([[0,1],[-w-e*math.cos(om*t),0]])@y.reshape(2,2)).ravel()
    for method in ['DOP853','Radau']:
        sol=solve_ivp(fun,(0,T),np.eye(2).ravel(),method=method,rtol=2e-10,atol=2e-12)
        if not sol.success:raise ArithmeticError('integrator failed')
        P=sol.y[:,-1].reshape(2,2);vals.append({'method':method,'matrix':P.tolist(),'det_residual':float(abs(np.linalg.det(P)-1)),'trace':float(np.trace(P))})
    tr=vals[0]['trace'];err=abs(tr-vals[1]['trace']);margin=abs(tr)-2
    verdict='NUMERICAL_GROWTH' if margin>max(1e-6,100*err) else 'NUMERICAL_BOUNDED' if margin< -max(1e-6,100*err) else 'INCONCLUSIVE_NEAR_BOUNDARY'
    if max(v['det_residual'] for v in vals)>1e-6 or err>1e-6:verdict='INCONCLUSIVE_INTEGRATORS'
    return verdict,{'floquet':{'status':verdict,'period':T,'integrators':vals,'trace_difference':err,'scope':'linear periodic oscillator; numerical, not certified'}}

def run(t,seconds=20,budget=2000):
    kind=t['kind'];methods=[m[0] for m in CATALOG if m[1]==kind]
    if not methods: return {'status':'UNKNOWN_UNSUPPORTED','methods':{m[0]:{'status':'NOT_APPLICABLE'} for m in CATALOG}}
    if budget<len(methods):return {'status':'UNKNOWN_BUDGET','required_method_budget':len(methods)}
    verdict,out=linear(t) if kind=='linear' else horizon(t) if kind=='horizon' else closed(t) if kind=='closed' else periodic(t,seconds)
    return {'status':verdict,'methods':{m[0]:out.get(m[0],{'status':'NOT_APPLICABLE','reason':'domain or method prerequisites not satisfied'}) for m in CATALOG}}

def audit(t,c,seconds=20,budget=2000):
    # Exact independent checks for linear certificates: rederive polynomial using determinant,
    # check Lyapunov identity and Sylvester criterion. Full replay also binds all fields.
    expected=run(t,seconds,budget)
    if t['kind']=='linear' and expected['status'] in ('CERTIFIED_EXPONENTIALLY_STABLE','NOT_EXPONENTIALLY_STABLE'):
        A=matrix(t);z=s.Symbol('z');coeff=s.Poly((z*s.eye(A.rows)-A).det(),z).all_coeffs()
        assert strings(coeff)==expected['methods']['hurwitz']['coefficients']
        p=expected['methods']['lyapunov']['P']
        if p is not None:
            P=s.Matrix([[s.Rational(x) for x in r] for r in p]);assert A.T*P+P*A==-s.eye(A.rows)
    if c!=expected:raise ValueError('certificate mismatch')
    return {'status':'REPLAY_VERIFIED','classification':expected['status'],'exact_classification':t['kind'] in ('linear','closed','horizon') and not expected['status'].startswith('UNKNOWN'), 'scope':'deterministic replay; numerical diagnostics not exact'}

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');a=p.parse_args()
    try:
        t=json.loads(Path(a.task).read_text());v=audit(t,json.loads(Path(a.audit).read_text()),a.seconds,a.budget) if a.audit else run(t,a.seconds,a.budget)
    except (ValueError,KeyError,TypeError,ArithmeticError,AssertionError,TimeoutError) as e:v={'status':'REJECTED','reason':str(e)}
    print(json.dumps(v,indent=2));return int(v['status']=='REJECTED')
if __name__=='__main__':raise SystemExit(main())
