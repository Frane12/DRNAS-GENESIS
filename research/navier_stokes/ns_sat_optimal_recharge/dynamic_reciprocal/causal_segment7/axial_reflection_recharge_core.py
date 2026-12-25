"""Actual reflection-equivariant full 3D Fourier sign panel, native CORE finite selector.
Every eligible row computed with Fraction pressure convolution and full raw convective output.
No CDCL fallback; finite selector CNF does not prove continuum or sustained growth.
"""
from fractions import Fraction as F
import itertools as it,argparse,json,pathlib,subprocess,sys
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scl(a,c):return(a[0]*c,a[1]*c)
Z=(F(0),F(0));I=(F(0),F(1))
def sums(a):
 r=Z
 for v in a:r=add(r,v)
 return r
def dot(k,v):return sums(scl(a,b) for a,b in zip(v,k))
def normdot(U,V):return sum(u[0]*v[0]+u[1]*v[1] for u,v in zip(U,V))
def phase(k,j):return [(F(1),F(0)),I,(F(-1),F(0)),(F(0),F(-1))][(k*j)%4]
def row(abc,h,nu=F(1,1000)):
 b,c,e,f=abc;r,s=F(4+c+f+h),F(4+b+e)
 if not 0<r<s:return None
 u={}
 for axis,bb,cc in [(1,b,c),(2,e,f)]:
  for m,C in [(0,(F(2),F(0))),(1,(F(bb,2),F(-cc,2))),(-1,(F(bb,2),F(cc,2)))]:
   for sign in (-1,1):
    k=[m,0,0];k[axis]=sign;v=[scl(C,F(1,2)),Z,Z];v[axis]=scl(C,F(-m*sign,2))
    if any(z!=Z for z in v):u[tuple(k)]=tuple(v)
 for m,i,j in it.product((-1,1),repeat=3):
  C=(F(0),F(-m*h,2));u[(m,i,j)]=(scl(C,F(1,4)),scl(C,F(-m*i,8)),scl(C,F(-m*j,8)))
 assert all(dot(k,v)==Z for k,v in u.items())
 # Exact independent Fourier reflection and reality verification.
 for k,v in u.items():
  assert u[tuple(-x for x in k)]==tuple((z[0],-z[1]) for z in v)
  for axis in (1,2):
   kk=list(k);kk[axis]=-kk[axis];vv=list(v);vv[axis]=scl(vv[axis],-1);assert u[tuple(kk)]==tuple(vv)
 p={};N={}
 for k,U in u.items():
  for l,V in u.items():
   m=tuple(a+b for a,b in zip(k,l));p[m]=add(p.get(m,Z),scl(mul(dot(k,V),dot(l,U)),-1))
   g=scl(mul(I,dot(l,U)),-1)
   N[m]=tuple(add(a,mul(g,v)) for a,v in zip(N.get(m,(Z,Z,Z)),V))
 assert p[(0,0,0)]==Z
 p={k:scl(v,F(1,sum(j*j for j in k))) for k,v in p.items() if any(k)}
 P=sum(sum(j*j for j in k)*normdot(U,N.get(k,(Z,Z,Z))) for k,U in u.items());A2=sum(sum(j*j for j in k)**2*normdot(U,U) for k,U in u.items())
 H=P-nu*A2
 def vel(j,lap=False):return tuple(sums(scl(mul(v[i],phase(k[0],j)),-sum(z*z for z in k) if lap else 1) for k,v in u.items()) for i in range(3))
 def grad(j):return tuple(sums(mul(mul(scl(I,k[i]),v),phase(k[0],j)) for k,v in p.items()) for i in range(3))
 assert vel(1)==((r,F(0)),Z,Z) and vel(0)==((s,F(0)),Z,Z)
 lu,lv=4-2*r-h,4-2*s
 assert vel(1,True)==((lu,F(0)),Z,Z) and vel(0,True)==((lv,F(0)),Z,Z)
 au,av=grad(1),grad(0);assert au[1:]==av[1:]==(Z,Z) and au[0][1]==av[0][1]==0
 ap,bp=-au[0][0],-av[0][0];vp,vv=nu*lu,nu*lv;q=r-s;qp=ap-bp;qd=qp+vp-vv
 # Db=(4 q^2−2 pi qd)/pi². Rational enclosure 3<pi<22/7; strict lower suffices.
 db_num_lo=4*q*q-2*(F(22,7) if qd>0 else F(3))*qd
 K=F(13,4)
 def stock(soft):
  hh=(lambda a:a**3/(a+1)) if soft else (lambda a:a*a)
  dh=(lambda a:a*a*(2*a+3)/(a+1)**2) if soft else (lambda a:2*a)
  delta=hh(r)-hh(s);B=K*delta*q
  def force(a,b):return K*((dh(r)*a-dh(s)*b)*q+delta*(a-b))
  Pbp,Vbp=force(ap,bp),force(vp,vv)
  return dict(B=B,Bp=Pbp,Bnu=Vbp,Bprime=Pbp+Vbp)
 return dict(abc=abc,h=h,nu=nu,r=r,s=s,q=q,P=P,D=nu*A2,H=H,qp=qp,qd=qd,db_num_lo=db_num_lo,ap=ap,av=bp,lapU=lu,lapV=lv,full=stock(False),soft=stock(True))
def portable(x):
 if isinstance(x,F):return str(x)
 if isinstance(x,dict):return {k:portable(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [portable(v) for v in x]
 return x
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',required=True);a=p.parse_args();out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
 rows=[]
 for abc in it.product(range(-2,3),repeat=4):
  for h in (-4,-3,-2,-1,1,2,3,4):
   x=row(abc,h)
   if x:rows.append(x)
 print('ROWS',len(rows),flush=True);assert len(rows)==1429
 strongest=row((2,-1,2,0),4)
 assert strongest['H']==F(3951,1000) and strongest['qp']==F(-64,3) and strongest['qd']==F(-32003,1500)
 assert strongest['full']['Bnu']==F(221,2000) and strongest['soft']['Bnu']==F(67613,691200)
 (out/'strongest_exact.json').write_text(json.dumps(portable(strongest),indent=2))
 (out/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2))
 def base(x):return x['H']>0 and x['q']<0 and x['qp']<0 and x['db_num_lo']>0 and x['full']['Bp']>0 and x['full']['Bprime']>0
 queries={
  'positive_H_b_Db_full_pressure_growth':base,
  'positive_H_full_viscosity_support':lambda x:base(x) and x['full']['Bnu']>0,
  'positive_H_full_and_soft_viscosity_support':lambda x:base(x) and x['full']['Bnu']>0 and x['soft']['Bp']>0 and x['soft']['Bprime']>0 and x['soft']['Bnu']>0,
  'impossible_angular_nonzero_reflection_axis':lambda x:False, # identically zero by proved symmetry, not arbitrary trajectory UNSAT
 }
 n=len(rows);bits=(n-1).bit_length();N=n+bits;domain=[tuple(range(1,n+1))]
 for i in range(1,n+1):domain.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,query in queries.items():
  good=[i+1 for i,r in enumerate(rows) if query(r)];clauses=domain+[(-i,) for i in range(1,n+1) if i not in good]
  # Check all exact row selectors without assigning irrelevant Boolean clauses.
  assert all((i in good)==query(rows[i-1]) for i in range(1,n+1))
  assert set(-c[0] for c in clauses if len(c)==1)==set(range(1,n+1))-set(good)
  for i in range(1,n+1):
   vals={i}|{(n+j+1)*(1 if ((i-1)>>j)&1 else -1) for j in range(bits)}
   assert all(any(v in vals for v in c) for c in domain[1+(i-1)*bits:1+i*bits])
  cnf=out/(name+'.cnf');cert=out/(name+'.cert')
  cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','30','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=90)
  (out/(name+'.core.json')).write_text(result.stdout)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,ans)
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1)) and all(any(v in vals for v in c) for c in clauses)
   chosen=[i for i in range(1,n+1) if i in vals];assert len(chosen)==1
   w=rows[chosen[0]-1];assert query(row(tuple(w['abc']),w['h']))
   (out/(name+'.witness.json')).write_text(json.dumps(portable(w),indent=2))
  print('CORE_RESULT',json.dumps(dict(query=name,qualifying=len(good),status=ans['status'],native=ans)),flush=True)
 print('STRONGEST',json.dumps(portable(strongest)),flush=True)
if __name__=='__main__':main()
