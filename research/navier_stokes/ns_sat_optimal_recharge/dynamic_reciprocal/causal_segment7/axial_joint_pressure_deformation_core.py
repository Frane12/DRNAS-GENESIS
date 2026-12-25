"""Exact joint axial pressure and negative-square chord evolution; same actual prior panel."""
from axial_mean_pressure_derivative_core import *
def apadd(A,B):
 z={}
 for k in set(A)|set(B):
  v=add(A.get(k,Z),B.get(k,Z))
  if v!=Z:z[k]=v
 return z
def apscale(A,c):return {k:scl(v,c) for k,v in A.items() if c}
def apdiff(A,B):return apadd(A,apscale(B,-1))
def axis_tensor(A,i,j,kind='G'):
 z={}
 for k,v in A.items():
  if kind=='G':v=mul(scl(I,k[j]),v[i])
  elif kind=='K':v=scl(v,-k[i]*k[j])
  elif kind=='lapG':v=scl(mul(scl(I,k[j]),v[i]),-sum(x*x for x in k))
  else:raise ValueError(kind)
  z[k[0]]=add(z.get(k[0],Z),v)
 return {k:v for k,v in z.items() if v!=Z}
def cov(s,A):return padd(avg(prod(s,A)),scale(pmul(avg(s),avg(A)),-1))
def moving_derivative(U,s,A,At):
 return padd(avg(At),avg(prod(U,der(A))),cov(s,A))
def joint(abc,h,nu=F(1,1000)):
 r=analyze(abc,h,nu)
 if not r:return None
 u=field(abc,h);N=conv(u,u);p=pressure(N);fN=projected(N);f=plus(fN,{k:tuple(scl(z,nu) for z in v) for k,v in lap(u).items()});U=axis(u)
 # Full reflection Symmetry implies G,K diagonal on actual axial line.
 for i in range(3):
  for j in range(3):
   if i!=j:assert not axis_tensor(u,i,j) and not axis_tensor(p,i,j,'K')
 ss=axis_tensor(u,0,0);tt=axis_tensor(u,1,1);ww=axis_tensor(u,2,2);dd=apdiff(tt,ww)
 assert apadd(apadd(ss,tt),ww)=={} and ss==der(U)
 sw=avg(ss);s2=avg(prod(ss,ss));d2=avg(prod(dd,dd));var=padd(s2,scale(pmul(sw,sw),-1));Q=padd(scale(var,F(1,2)),scale(d2,F(1,6)))
 k11=axis_tensor(p,0,0,'K');kd=apdiff(axis_tensor(p,1,1,'K'),axis_tensor(p,2,2,'K'))
 ls=axis_tensor(u,0,0,'lapG');ld=apdiff(axis_tensor(u,1,1,'lapG'),axis_tensor(u,2,2,'lapG'))
 # Actual material equations Ds=-s²-K11+ν∆s, Dd=s*d-(K22-K33)+ν∆d.
 self_s=apscale(prod(ss,ss),-1);self_d=prod(ss,dd);pr_s=apscale(k11,-1);pr_d=apscale(kd,-1);vi_s=apscale(ls,nu);vi_d=apscale(ld,nu)
 Dt_s=apadd(apadd(self_s,pr_s),vi_s);Dt_d=apadd(apadd(self_d,pr_d),vi_d)
 st=axis_tensor(f,0,0);dt=apdiff(axis_tensor(f,1,1),axis_tensor(f,2,2))
 assert apadd(st,prod(U,der(ss)))==Dt_s and apadd(dt,prod(U,der(dd)))==Dt_d
 def part(xs,xd):
  return padd(avg(prod(ss,xs)),scale(pmul(sw,avg(xs)),-1),scale(avg(prod(dd,xd)),F(1,3)))
 Nself=part(self_s,self_d);Npressure=part(pr_s,pr_d);Nvisc=part(vi_s,vi_d)
 Ngeometry=padd(scale(cov(ss,prod(ss,ss)),F(1,2)),scale(pmul(sw,var),-1),scale(cov(ss,prod(dd,dd)),F(1,6)))
 Qp=padd(Nself,Npressure,Nvisc,Ngeometry)
 swp=moving_derivative(U,ss,ss,st);s2p=moving_derivative(U,ss,prod(ss,ss),apscale(prod(ss,st),2));d2p=moving_derivative(U,ss,prod(dd,dd),apscale(prod(dd,dt),2))
 independent=padd(scale(s2p,F(1,2)),scale(pmul(sw,swp),-1),scale(d2p,F(1,6)))
 assert trim(independent)==trim(Qp)
 # exact intrinsic b derivative, same whole actual axis chord and sign preservation.
 b=scale(sw,-1);bp=scale(swp,-1);bv=scale(avg(ls),nu)
 rhs=padd(scale(pmul(b,b),F(1,2)),r['a']['poly'],scale(Q,-1),scale(bv,-1))
 assert trim(rhs)==trim(bp)
 net=padd(r['a']['poly'],scale(Q,-1));netp=padd(r['a_prime']['poly'],scale(Qp,-1))
 r.update(Qneg=pack(Q),Qnegprime=pack(Qp),Qnegprime_self=pack(Nself),Qnegprime_pressure=pack(Npressure),Qnegprime_visc=pack(Nvisc),Qnegprime_geometry=pack(Ngeometry),net=pack(net),netprime=pack(netp),b=pack(b),bprime=pack(bp),b_visc=pack(scale(bv,-1)))
 return r
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);x=ap.parse_args();out=pathlib.Path(x.out);out.mkdir(parents=True,exist_ok=True)
 prior=json.loads(pathlib.Path(__file__).with_name('exact_40_intrinsic_axial_chord_audit.json').read_text())['rows'];rows=[];seen=set()
 for r in prior:
  q0=joint(tuple(r['abc']),r['h']);assert q0 and q0['H']>0 and q0['q']<0
  assert trim(q0['Qneg']['poly'])==trim([F(v) for v in r['negative']['poly']])
  q0['family']='prior40';rows.append(q0);seen.add((tuple(r['abc']),r['h']))
 rng=random.Random(20261225);pool=list(it.product(range(-3,4),repeat=4));rng.shuffle(pool)
 for abc in pool[:200]:
  for h in [rng.choice([-5,-4,-3,-2,-1,1,2,3,4,5])]:
   if (abc,h) in seen:continue
   q0=joint(abc,h)
   if q0 and q0['H']>0 and q0['q']<0:
    q0['family']='additional';rows.append(q0);seen.add((abc,h))
 assert len(rows)==59
 def inc(r):return r['a']['sign']==1 and r['a_prime']['sign']==1
 def both(r):return inc(r) and r['Qneg']['sign']==1
 queries={
  'a_increasing_Qneg_increasing':lambda r:both(r) and r['Qnegprime']['sign']==1,
  'a_increasing_Qneg_decreasing':lambda r:both(r) and r['Qnegprime']['sign']==-1,
  'a_increasing_net_positive_net_increasing':lambda r:both(r) and r['net']['sign']==1 and r['netprime']['sign']==1,
  'a_increasing_Qneg_increasing_net_increasing':lambda r:both(r) and r['Qnegprime']['sign']==1 and r['netprime']['sign']==1,
  'prior40_a_increasing_net_increasing':lambda r:r['family']=='prior40' and both(r) and r['netprime']['sign']==1,
  'prior40_a_increasing_Qneg_increasing':lambda r:r['family']=='prior40' and both(r) and r['Qnegprime']['sign']==1,
  'a_increasing_net_increasing_bprime_positive':lambda r:both(r) and r['netprime']['sign']==1 and r['bprime']['sign']==1,
  'Qneg_increasing_net_increasing_without_a_increase':lambda r:r['a']['sign']==1 and r['a_prime']['sign']==-1 and r['Qnegprime']['sign']==1 and r['netprime']['sign']==1,
 }
 (out/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2))
 keys=['a_prime','Qneg','Qnegprime','Qnegprime_self','Qnegprime_pressure','Qnegprime_visc','Qnegprime_geometry','net','netprime','bprime']
 for label,rr in [('prior40',[r for r in rows if r['family']=='prior40']),('all59',rows),('a_increasing',[r for r in rows if both(r)])]:
  print('COUNTS',json.dumps(dict(group=label,n=len(rr),signs={k:{str(s):sum(r[k]['sign']==s for r in rr) for s in [-1,0,1,None]} for k in keys})),flush=True)
 for r in rows:
  if inc(r):print('INCREASING',json.dumps(portable(r)),flush=True)
 n=len(rows);bits=(n-1).bit_length();N=n+bits;dom=[tuple(range(1,n+1))]
 for i in range(1,n+1):dom.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,query in queries.items():
  good=[i+1 for i,r in enumerate(rows) if query(r)];gset=set(good);clauses=dom+[(-i,) for i in range(1,n+1) if i not in gset]
  assert set(-c[0] for c in clauses if len(c)==1)==set(range(1,n+1))-gset
  cnf=out/(name+'.cnf');cert=out/(name+'.cert');cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=60)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,ans)
  info=dict(query=name,qualifying=len(good),total=n,status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1)) and all(any(v in vals for v in cl) for cl in clauses)
   ci=[i for i in vals if 0<i<=n];assert len(ci)==1 and ci[0] in good
   r=rows[ci[0]-1];w=joint(tuple(r['abc']),r['h'],r['nu']);w['family']=r['family'];assert query(w);info['witness']=portable(w)
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()
