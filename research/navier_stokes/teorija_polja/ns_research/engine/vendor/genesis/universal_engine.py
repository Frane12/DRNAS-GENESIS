"""Typed transfer of stability proofs across continuous, discrete and second-order systems.
No arbitrary code or expressions accepted. Certificates checked in separate rational arithmetic.
"""
import argparse,json,hashlib,time
from pathlib import Path
from fractions import Fraction as Q
import sympy as s

def digest(t):return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def mat(a):
 n=len(a)
 if not 1<=n<=4 or any(len(row)!=n for row in a):raise ValueError('matrix dimension 1..4')
 if any(type(x) not in (str,int) or len(str(x))>80 for row in a for x in row):raise ValueError('coefficient length')
 return s.Matrix([[s.Rational(str(Q(str(x)))) for x in row] for row in a])
def encode(A):return [[str(x) for x in row] for row in A.tolist()]
def pd(P):return P==P.T and all(P[:i,:i].det()>0 for i in range(1,P.rows+1))
def canonical(t):
 keys=set(t)
 if keys=={'A'}:return mat(t['A']),'continuous','identity'
 if keys=={'B'}:return mat(t['B']),'discrete','identity'
 if keys=={'M','D','K'}:
  M,D,K=[mat(t[k]) for k in ('M','D','K')];n=M.rows
  if M.shape!=D.shape or M.shape!=K.shape or not pd(M):raise ValueError('incompatible matrices or mass not positive definite')
  return s.zeros(n).row_join(s.eye(n)).col_join((-M.inv()*K).row_join(-M.inv()*D)),'continuous','first_order_lift'
 raise NotImplementedError('unrecognized structure')
def lyap(A):
 n=A.rows;z=s.symbols('p:'+str(n*n));P=s.Matrix(n,n,z);v=s.linsolve(list(A.T*P+P*A+s.eye(n)),z)
 if v==s.EmptySet:return None
 x=next(iter(v));return None if any(e.free_symbols for e in x) else s.Matrix(n,n,x)
def margin(A,P,domain):return -(A.T*P+P*A) if domain=='continuous' else P-A.T*P*A

def run(t,seconds=20,budget=2000):
 out={'task_sha256':digest(t),'status':'UNKNOWN','trace':[]};deadline=time.monotonic()+seconds
 try:A,domain,lift=canonical(t)
 except NotImplementedError:return dict(out,status='UNKNOWN_UNSUPPORTED')
 except (ValueError,TypeError,KeyError,ZeroDivisionError):return dict(out,status='UNKNOWN_DOMAIN')
 out.update(domain=domain,transform=lift)
 def tick(name):
  if len(out['trace'])>=budget or time.monotonic()>deadline:raise TimeoutError
  out['trace'].append(name)
 def accept(P,method):
  if P is not None and pd(P) and pd(margin(A,P,domain)):
   return dict(out,status='CERTIFIED_STABLE',method=method,P=encode(P))
 try:
  tick('identity_energy');r=accept(s.eye(A.rows),'identity_energy')
  if r:return r
  # Convert discrete stability to continuous stability; reuse one proof operator.
  if domain=='discrete':
   tick('cayley_transform');I=s.eye(A.rows);T=None if (A+I).det()==0 else (A-I)*(A+I).inv()
  else:T=A
  if T is not None:
   tick('continuous_lyapunov');r=accept(lyap(T),'cayley_lyapunov' if domain=='discrete' else 'continuous_lyapunov')
   if r:return r
  if A.rows==2:
   tick('quadratic_stability_test');tr,det=A.trace(),A.det()
   margins=[-tr,det] if domain=='continuous' else [1-tr+det,1+tr+det,1-det]
   if any(v<=0 for v in margins):
    return dict(out,status='CERTIFIED_NOT_STRICTLY_STABLE',method='quadratic_stability_test',margins=list(map(str,margins)))
  tick('spectral_witness')
  # Only exact rational real/imaginary eigenpairs. No unsupported algebraic claims.
  for e,_,vs in A.eigenvects():
   er,ei=e.as_real_imag()
   if not (er.is_Rational and ei.is_Rational):continue
   if not (er>=0 if domain=='continuous' else er*er+ei*ei>=1):continue
   for v in vs:
    re,im=zip(*(x.as_real_imag() for x in v))
    if all(x.is_Rational for x in (*re,*im)):
     return dict(out,status='CERTIFIED_NOT_STRICTLY_STABLE',method='spectral_witness',e=[str(er),str(ei)],v_re=list(map(str,re)),v_im=list(map(str,im)))
 except TimeoutError:return dict(out,status='UNKNOWN_BUDGET')
 return out

def main():
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');a=p.parse_args();t=json.loads(Path(a.task).read_text())
 if a.audit:
  from audit_universal import verify
  ok=verify(t,json.loads(Path(a.audit).read_text()));print(json.dumps({'accepted':ok}));return 0 if ok else 1
 print(json.dumps(run(t,a.seconds,a.budget),indent=2));return 0
if __name__=='__main__':raise SystemExit(main())
