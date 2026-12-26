"""Exact finite panel for actual projected periodic tangent shear history, strict interval by concavity.
Native CORE has no CDCL fallback. A catalogue query only, not unforced NS continuum UNSAT."""
from fractions import Fraction as F
import pathlib,sys,subprocess,itertools,json,hashlib
def exp_cap(x,N=30):
 term=F(1);total=term
 for i in range(1,N+1):term*=x/i;total+=term
 assert x<N+2
 return total+term*x/(N+1)/(1-x/(N+2))
def row(A,B,C,nu,T):
 assert min(A,B,C,nu,T)>0
 X=C+A*B*T; e=exp_cap(2*nu*T)
 f0=A*B*C/4-nu*(C*C+B*B)/2
 fTlower=A*B*X/4-nu*(X*X+B*B*e)/2
 # F(t) strictly concave, true lower minimum at endpoints.
 lower=min(f0,fTlower)
 ratio0=A*B*C/(2*nu*(C*C+B*B))
 ratio_lower=A*B*C/(2*nu*(X*X+B*B*e))
 return dict(A=A,B=B,C=C,nu=nu,T=T,f0=f0,fTlower=fTlower,lower=lower,ratio0=ratio0,ratio_lower=ratio_lower)
def portable(x):
 if isinstance(x,F): return str(x)
 if isinstance(x,dict):return {k:portable(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [portable(v) for v in x]
 return x
def independent(x):
 A,B,C,nu,T=(x[k] for k in ('A','B','C','nu','T'))
 # Independent integration of trigonometric Fourier magnitudes and signs.
 # w_x=-X exp(-2νt) cos y cos z; w_y=B exp(-νt) cos z.
 # Sum squares: cos² averages 1/2 independently.
 C0=A*B*C*F(1,2)**2
 D0=nu*(2*C*C*F(1,2)**2+B*B/2)
 assert C0-D0==x['f0']
 assert C0/D0==x['ratio0']
 # Scalar terminal Taylor exp lower and remainder upper computed independently via factorial.
 import math
 s=2*nu*T;upper=sum(s**i/F(math.factorial(i)) for i in range(31))+(s**31/F(math.factorial(31)))/(1-s/32)
 y=C+A*B*T
 assert A*B*y/4-nu*(2*y*y/4+B*B*upper/2)==x['fTlower']
 assert min(C0-D0,x['fTlower'])==x['lower']
 assert C0/(nu*(2*y*y/4+B*B*upper/2))==x['ratio_lower']
def main():
 o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
 rows=[row(*v) for v in itertools.product(map(F,(1,2,4)),map(F,('1/2',1,2)),map(F,('1/2',1,2)),map(F,('1/1000','1/100','1/10',1)),map(F,('1/4',1,2)))]
 for r in rows:independent(r)
 q={'instantaneous_growth_with_viscosity':lambda r:r['f0']>0,
 'certified_entire_interval_growth':lambda r:r['lower']>0,
 'persistent_ratio_above_100':lambda r:r['ratio_lower']>100,
 'instantaneous_alignment_but_decay':lambda r:r['f0']<0,
 'growth_at_t0_above_100':lambda r:r['ratio0']>100 and r['f0']>0,
 'certified_growth_with_ratio0_at_most_one':lambda r:r['lower']>0 and r['ratio0']<=1}
 n=len(rows);bits=(n-1).bit_length();N=n+bits;dom=[tuple(range(1,n+1))]
 for i in range(1,n+1):dom.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 (o/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2))
 for name,p in q.items():
  good=[i+1 for i,r in enumerate(rows) if p(r)];gset=set(good)
  clauses=dom+[(-i,) for i in range(1,n+1) if i not in gset]
  assert set(-c[0] for c in clauses if len(c)==1)==set(range(1,n+1))-gset
  cnf=o/(name+'.cnf');cert=o/(name+'.cert')
  cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=60)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,result.stdout,result.stderr)
  info=dict(query=name,qualifying=len(good),total=n,status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1));assert all(any(v in vals for v in c) for c in clauses)
   ci=[i for i in vals if 0<i<=n];assert len(ci)==1 and ci[0] in good
   r=rows[ci[0]-1];independent(r);assert p(r);info['witness']=portable(r)
  print('CORE_RESULT',json.dumps(info),flush=True)
 # Quantitative true full NS perturbation, not merely tangent.
 nu=F(1,100);eps=F(1,100);r=row(F(1),F(1),F(1),nu,F(1));assert r['lower']==F(6,25)
 tangent_lower=F(24,25)*r['lower']
 grad=F(151,100);assert (F(3,4)**2+(F(3,4)*(1+eps))**2)<grad**2
 err=F(3,8)*eps+nu*(4*grad*eps+(grad*eps)**2)
 assert err<F(1,200) and tangent_lower-err>F(9,40)
 print('ACTUAL_NS_FULL_LOWER',json.dumps(portable(dict(eps=eps,nu=nu,tangent_lower=tangent_lower,derivative_error=err,actual_normalized_derivative_lower=tangent_lower-err))),flush=True)
if __name__=='__main__':main()
