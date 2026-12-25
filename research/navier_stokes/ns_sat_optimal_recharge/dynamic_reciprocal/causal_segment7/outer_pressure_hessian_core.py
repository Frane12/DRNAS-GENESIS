"""Exact full-pressure material gradient audit on a genuine periodic 3D panel."""
from soft_speed_excess_core_panel import *
def deriv(U,k,i):
 return tuple(mul(scl(I,k[i]),v) for v in U)
def conv(u):
 N={}
 for k,U in u.items():
  for l,V in u.items():
   m=tuple(a+b for a,b in zip(k,l)); c=mul(I,dotk(l,U))
   W=tuple(scl(mul(c,v),-1) for v in V)
   N[m]=tuple(add(a,b) for a,b in zip(N.get(m,(Z,Z,Z)),W))
 return N
def point(terms,j,di=()):
 key=(id(terms),j,di)
 if key in pointcache:return pointcache[key]
 r=[]
 for i in range(3):
  v=sums(mul(mul(a[i],phase(k[0],j)),factor(k,di)) for k,a in terms.items())
  assert v[1]==0
  r.append(v[0])
 pointcache[key]=r
 return r
def factor(k,di):
 v=(F(1),F(0))
 for i in di:v=mul(v,scl(I,k[i]))
 return v
def hess(p,j,i,l):
 v=sums(mul(mul(a,phase(k[0],j)),factor(k,(i,l))) for k,a in p.items()); assert v[1]==0
 return v[0]
def normdot(U,V):return sum(u[0]*v[0]+u[1]*v[1] for u,v in zip(U,V))
def matrixprod(A,B):return [[sum(A[i][l]*B[l][j] for l in range(3)) for j in range(3)] for i in range(3)]
def make(abc,h):
 b,c,e,f=abc; u=field(coeff(2,b,c),coeff(2,e,f))
 if h:
  for m,i,s in it.product((-1,1),repeat=3):
   C=(F(0),F(-m*h,2));u[(m,i,s)]=(scl(C,F(1,4)),scl(C,F(-m*i,8)),scl(C,F(-m*s,8)))
 return u
pointcache={}
def metrics2(abc,h,nu,W=F(1)):
 pointcache.clear()
 u=make(abc,h); assert all(dotk(k,v)==Z for k,v in u.items())
 N=conv(u);p=pressure(u); w={}
 for k in set(u)|set(N)|set(p):
  w[k]=tuple(add(add(N.get(k,(Z,Z,Z))[i],mul(scl(I,-k[i]),p.get(k,Z))),scl(u.get(k,(Z,Z,Z))[i],-nu*sum(a*a for a in k))) for i in range(3))
 assert all(dotk(k,v)==Z for k,v in w.items())
 P=sum(sum(k0*k0 for k0 in k)*normdot(U,N.get(k,(Z,Z,Z))) for k,U in u.items())
 A2=sum(sum(k0*k0 for k0 in k)**2*normdot(U,U) for k,U in u.items())
 H=P-nu*A2
 def end(j):
  U=point(u,j);assert U[1:]==[0,0]
  A=[[point(u,j,(l,))[i] for l in range(3)] for i in range(3)]
  K=[[hess(p,j,i,l) for l in range(3)] for i in range(3)]
  AAsq=matrixprod(A,A);trace=sum(K[i][i] for i in range(3));assert trace==-sum(AAsq[i][i] for i in range(3))
  lapA=[[sum(point(u,j,(l,m,m))[i] for m in range(3)) for l in range(3)] for i in range(3)]
  DA=[[point(w,j,(l,))[i]+sum(U[m]*point(u,j,(l,m))[i] for m in range(3)) for l in range(3)] for i in range(3)]
  assert all(DA[i][l]==-AAsq[i][l]-K[i][l]+nu*lapA[i][l] for i,l in it.product(range(3),repeat=2))
  p1=pgrad(p,j);lap=sum(point(u,j,(m,m))[0] for m in range(3));a=-p1+nu*lap
  arate=point(w,j)[0]+sum(U[m]*A[0][m] for m in range(3));assert a==arate
  assert all(A[i][l]==K[i][l]==0 for i,l in it.product(range(3),repeat=2) if i!=l and (i==0 or l==0))
  return dict(U=U[0],A=A,K=K,DA=DA,V=nu*lapA[0][0],p1=p1,lap=lap,a=a)
 U,V=end(1),end(0);r,s=U['U'],V['U'];q=r-s
 if r<=0 or s<=0:return None
 b,c,e,f=abc
 ex=component(r,s,U['p1'],V['p1'],tuple(U['A'][i][i] for i in range(3)),tuple(V['A'][i][i] for i in range(3)),U['a'],V['a'],U['lap'],V['lap'],nu,W,'ex')
 rank=any(k[0] and k[1] for k in u) and any(k[0] and k[2] for k in u)
 # Closing pair q<0, qdot<0, pressure acceleration difference negative feeds compression.
 qp=V['p1']-U['p1']; qv=nu*(U['lap']-V['lap']); qd=U['a']-V['a'];assert qd==qp+qv
 row=dict(abc=abc,h=h,nu=nu,r=r,s=s,q=q,P=P,D=nu*A2,H=H,rank=rank,U=U,V=V,qp=qp,qv=qv,qd=qd,ex=ex)
 return row
def portable(x):
 if isinstance(x,F):return str(x)
 if isinstance(x,dict):return {k:portable(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [portable(v) for v in x]
 return x
def main():
 a=argparse.ArgumentParser();a.add_argument('--out');x=a.parse_args()
 rows=[r for abc in it.product(range(-1,2),repeat=4) for h in (-2,-1,0,1,2) for nu in (F(1,1000),F(1,10)) if (r:=metrics2(abc,h,nu)) is not None]
 def active(r):return r['rank'] and r['H']>0 and r['q']<0
 def k11(r,e):return r[e]['K'][0][0]
 def da11(r,e):return r[e]['DA'][0][0]
 queries={
 'H_positive_compression':active,
 'H_positive_pressure_feeds_compression':lambda r:active(r) and r['qp']<0 and r['qd']<0,
 'H_positive_pressure_opposes_compression':lambda r:active(r) and r['qp']>0,
 'H_positive_pressure_both_local_K_axial_positive':lambda r:active(r) and k11(r,'U')>0 and k11(r,'V')>0,
 'H_positive_pressure_both_local_K_axial_negative':lambda r:active(r) and k11(r,'U')<0 and k11(r,'V')<0,
 'H_positive_local_compression_deepens_two_endpoints':lambda r:active(r) and da11(r,'U')<0 and da11(r,'V')<0,
 'H_positive_critical_excess_grows_pressure_opposes':lambda r:active(r) and r['ex']['Dlo']>0 and r['ex']['P']<0,
 'H_positive_critical_excess_grows_pressure_feeds':lambda r:active(r) and r['ex']['Dlo']>0 and r['ex']['P']>0,
 }
 for name,q in queries.items():
  good=[i+1 for i,r in enumerate(rows) if q(r)]
  print('PANEL',json.dumps({'query':name,'qualifying':len(good),'total':len(rows),'first':portable(rows[good[0]-1]) if good else None}),flush=True)
 if not x.out:return
 out=pathlib.Path(x.out);out.mkdir(parents=True,exist_ok=True)
 (out/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2))
 n=len(rows);bits=(n-1).bit_length();N=n+bits
 domain=[tuple(range(1,n+1))]
 for i in range(1,n+1):domain.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,q in queries.items():
  good=[i+1 for i,r in enumerate(rows) if q(r)];gset=set(good)
  clauses=domain+[(-i,) for i in range(1,n+1) if i not in gset]
  # independent every row audit, index bits uniqueness constructive.
  for i in range(1,n+1):
   vals={i}|{-j for j in range(1,n+1) if j!=i}|{(n+j+1)*(1 if ((i-1)>>j)&1 else -1) for j in range(bits)}
   assert all(any(v in vals for v in c) for c in clauses)==(i in gset)
  cnf=out/(name+'.cnf');cert=out/(name+'.cert')
  cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','10','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=40)
  (out/(name+'.core.json')).write_text(result.stdout)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,result.stdout,result.stderr)
  info=dict(query=name,qualifying=len(good),status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1));assert all(any(v in vals for v in c) for c in clauses)
   chosen=[i for i in vals if 0<i<=n];assert len(chosen)==1 and chosen[0] in good
   r=rows[chosen[0]-1];w=metrics2(tuple(r['abc']),r['h'],r['nu']);assert q(w)
   info['witness']=portable(w);(out/(name+'.witness.json')).write_text(json.dumps(portable(w),indent=2))
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()
