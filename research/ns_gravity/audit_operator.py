"""Exact restricted strain form, independent numerical operator checks; no NHC receipt."""
import json
from pathlib import Path
import sympy as s
import numpy as np
from operator_model import Model

def check(ok,msg):
    if not ok: raise RuntimeError(msg)
a,b,x,y,z,sign=s.symbols('a b x y z sign', real=True)
nu=s.Rational(1,100)
l=s.Matrix([sign*s.sin(y),0,0]);h=s.Matrix([-b*s.cos(2*x+y+z),a*s.cos(2*x+z)+2*b*s.cos(2*x+y+z),0]);S=(l.jacobian([x,y,z])+l.jacobian([x,y,z]).T)/2
def avg(f):
    for v in [x,y,z]: f=s.integrate(s.expand(f),(v,0,2*s.pi))/(2*s.pi)
    return s.simplify(f)
G=avg(-h.dot(S*h));U2=avg(h.dot(h));D=nu*avg(sum(h.diff(v).dot(h.diff(v)) for v in [x,y,z]))
check(G==a*b*sign/4,'strain form');check(U2==a*a/2+5*b*b/2,'norm');check(D==a*a/40+3*b*b/20,'diffusion')
X,Y=s.symbols('X Y',real=True);R=s.Matrix([[s.Rational(-1,20),sign/(4*s.sqrt(5))],[sign/(4*s.sqrt(5)),s.Rational(-3,50)]])
check(s.expand((G-D).subs({a:s.sqrt(2)*X,b:s.sqrt(s.Rational(2,5))*Y})-s.Matrix([X,Y]).dot(R*s.Matrix([X,Y])))==0,'compressed matrix')
maxeig=(s.sqrt(501)-11)/200
for sg in [-1,1]:
    check(s.simplify(max(R.subs(sign,sg).eigenvals())-maxeig)==0 and maxeig>0,'positive direction')
    check(s.simplify((G-D).subs({a:1,b:sg,sign:sg}))==s.Rational(3,40),'growth both signs')
    check(s.simplify((G-D).subs({a:sg,b:sg,sign:sg}))==(s.Rational(3,40) if sg==1 else -s.Rational(17,40)),'actual initial rate')
rng=np.random.default_rng(2001);errs=[];serrs=[];cnt=0
for shell in [6,9]:
    M=Model(shell)
    for case in ['witness','minuswitness']:
        c=M.start(case);A,f=M.operator(c);u=M.xyz(c);l=u*M.low[:,None];H=(A+A.conj().T)/2
        for i in range(20):
            d=rng.normal(size=M.d)+1j*rng.normal(size=M.d);d/=np.linalg.norm(d);hc=np.zeros_like(c);hc[M.hi]=d.reshape(-1,2);v=M.xyz(hc)
            ref=-M.coeff(M.adv(u,v)+M.adv(v,l))[M.hi].ravel()-M.diff*d
            errs.append(float(np.linalg.norm(A@d-ref)));serrs.append(float(abs(np.vdot(d,H@d).real+np.vdot(v,M.adv(v,l)).real+M.nu*np.sum(M.k2[:,None]*abs(v)**2))));cnt+=1
check(max(errs)<1e-12 and max(serrs)<1e-12,'operator test')
root=Path(__file__).parent;files=sorted(root.glob('*_K*.json'));records=[json.loads(p.read_text()) for p in files]
for r in records:
    check(r['max_operator_identity_error']<1e-12,'trajectory decomposition');check(max(x['reconstruction_error'] for x in r['rows'])<1e-12,'variation of constants');check(max(x['energy_rate_residual'] for x in r['rows'])<1e-12,'energy')
refine={}
for c in ['witness','minuswitness']:
    c1=json.loads((root/f'{c}_9_0.025_K1.json').read_text());c2=json.loads((root/f'{c}_9_0.0125_K1.json').read_text());refine[c]=max(abs(a[k]-b[k]) for a,b in zip(c1['rows'],c2['rows']) for k in ['propagator_gain','band_gain','high_norm','alpha']);check(refine[c]<1e-6,'time refinement')
result=dict(exact_restricted_form='PASS',positive_logarithmic_norm_lower_bound=str(maxeig),lower_bound_float=float(maxeig),random_operator_checks=cnt,max_operator_residual=max(errs),max_symmetric_residual=max(serrs),trajectory_runs=len(records),max_trajectory_identity=max(r['max_operator_identity_error'] for r in records),max_reconstruction=max(x['reconstruction_error'] for r in records for x in r['rows']),max_energy_residual=max(x['energy_rate_residual'] for r in records for x in r['rows']),time_refinement=refine,nhc_receipt=False)
(root/'audit_result.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
