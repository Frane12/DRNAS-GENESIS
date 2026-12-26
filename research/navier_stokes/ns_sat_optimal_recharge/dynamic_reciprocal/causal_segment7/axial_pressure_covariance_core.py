"""Exact full-pressure material axial covariance C′. All 59 prior fields, native CORE finite selector."""
from axial_joint_pressure_deformation_core import *
def covariance(A,B):return padd(avg(prod(A,B)),scale(pmul(avg(A),avg(B)),-1))
def psq(x):return pmul(x,x)
def cov_audit(abc,h,nu=F(1,1000)):
 r=joint(abc,h,nu)
 if not r:return None
 u=field(abc,h);N=conv(u,u);p=pressure(N);fN=projected(N);fV=lap(u);f=plus(fN,{k:tuple(scl(z,nu) for z in v) for k,v in fV.items()})
 nN=plus(conv(fN,u),conv(u,fN));nV=plus(conv(fV,u),conv(u,fV));ptN=pressure(nN);ptV=pressure(nV)
 # exact full Poisson tangent from all generated modes, no axial pressure approximation
 K=axis(p,True);KtN=axis(ptN,True);KtV=axis(ptV,True);Kt=apadd(KtN,apscale(KtV,nu));U=axis(u);s=axis_tensor(u,0,0);d=apdiff(axis_tensor(u,1,1),axis_tensor(u,2,2))
 st=axis_tensor(f,0,0);Ds=apadd(st,prod(U,der(s)));Dk=apadd(Kt,prod(U,der(K)))
 B=apadd(apscale(prod(d,d),F(1,6)),apscale(axis_tensor(u,0,0,'lapG'),nu))
 assert Ds==apadd(apadd(apscale(prod(s,s),F(-1,2)),apscale(K,-1)),B)
 m=avg(s);a=avg(K);C=covariance(s,K);Vk=covariance(K,K);V=covariance(s,s)
 b=scale(m,-1);C21=padd(covariance(prod(s,s),K),scale(pmul(m,C),-2))
 bC=pmul(b,C);kB=covariance(K,B);sDk=covariance(s,Dk);sKtN=covariance(s,KtN);sKtV=scale(covariance(s,KtV),nu);sAdvK=covariance(s,prod(U,der(K)))
 assert trim(sDk)==trim(padd(sKtN,sKtV,sAdvK))
 total=padd(bC,scale(Vk,-1),scale(C21,F(1,2)),kB,sDk)
 # independent central moment derivative and actual moving-endpoint/chord derivative
 direct=padd(covariance(K,Ds),covariance(s,Dk),C21)
 mt=moving_derivative(U,s,s,st);at=moving_derivative(U,s,K,Kt)
 skt=apadd(prod(st,K),prod(s,Kt));sktmean=moving_derivative(U,s,prod(s,K),skt)
 independent=padd(sktmean,scale(pmul(mt,a),-1),scale(pmul(m,at),-1))
 assert trim(total)==trim(direct)==trim(independent)
 assert trim(at)==trim(r['a_prime']['poly'])
 # pressure-variance square identity checked directly by raw moment expansion.
 s2=avg(prod(s,s));s3=avg(prod(prod(s,s),s));s4=avg(prod(prod(s,s),prod(s,s)));m2=psq(m);m4=psq(m2)
 fourth=padd(s4,scale(pmul(m,s3),-4),scale(pmul(m2,s2),6),scale(m4,-3));V4=padd(fourth,scale(psq(V),-1))
 k_center2=padd(avg(prod(K,prod(s,s))),scale(pmul(m,avg(prod(s,K))),-2),pmul(m2,a))
 zmean=padd(a,scale(V,F(-1,4)))
 z2mean=padd(avg(prod(K,K)),scale(k_center2,F(-1,2)),scale(fourth,F(1,16)))
 zvar=padd(z2mean,scale(psq(zmean),-1))
 assert trim(padd(scale(Vk,-1),scale(C21,F(1,2))))==trim(padd(scale(zvar,-1),scale(V4,F(1,16))))
 r.update(C=pack(C),Cprime=pack(total),bC=pack(bC),minus_Vark=pack(scale(Vk,-1)),half_mu21=pack(scale(C21,F(1,2))),Cov_kB=pack(kB),Cov_sDtk=pack(sDk),Cov_sKt_inviscid=pack(sKtN),Cov_sKt_visc=pack(sKtV),Cov_sAdvk=pack(sAdvK),Vark=pack(Vk),Var_s=pack(V),center_fourth=pack(fourth),variance_square=pack(zvar),variance_center_square=pack(V4))
 return r
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);x=ap.parse_args();out=pathlib.Path(x.out);out.mkdir(parents=True,exist_ok=True)
 prior=json.loads(pathlib.Path(__file__).with_name('exact_40_intrinsic_axial_chord_audit.json').read_text())['rows'];rows=[];seen=set()
 for r in prior:
  q0=cov_audit(tuple(r['abc']),r['h']);assert q0 and q0['H']>0 and q0['q']<0
  q0['family']='prior40';rows.append(q0);seen.add((tuple(r['abc']),r['h']))
 rng=random.Random(20261225);pool=list(it.product(range(-3,4),repeat=4));rng.shuffle(pool)
 for abc in pool[:200]:
  for h in [rng.choice([-5,-4,-3,-2,-1,1,2,3,4,5])]:
   if (abc,h) in seen:continue
   q0=cov_audit(abc,h)
   if q0 and q0['H']>0 and q0['q']<0:
    q0['family']='additional';rows.append(q0);seen.add((abc,h))
 assert len(rows)==59
 posA=lambda r:r['a']['sign']==1 and r['a_prime']['sign']==1
 posC=lambda r:r['C']['sign']==1 and r['Cprime']['sign']==1
 queries={
  'C_positive_Cprime_positive':posC,
  'C_positive_Cprime_positive_Xiprime_positive':lambda r:posC(r) and r['netprime']['sign']==1,
  'C_positive_Cprime_positive_Xiprime_positive_bprime_positive':lambda r:posC(r) and r['netprime']['sign']==1 and r['bprime']['sign']==1,
  'seven_a_a_prime_positive_C_positive_Cprime_positive':lambda r:posA(r) and posC(r),
  'seven_a_a_prime_positive_C_positive_Cprime_positive_Xiprime_positive':lambda r:posA(r) and posC(r) and r['netprime']['sign']==1,
  'C_positive_Cprime_negative':lambda r:r['C']['sign']==1 and r['Cprime']['sign']==-1,
  'Cprime_positive_pressure_covariance_negative':lambda r:posC(r) and r['Cov_sDtk']['sign']==-1,
  'Cprime_positive_square_negative':lambda r:posC(r) and r['minus_Vark']['sign']==-1,
 }
 (out/'rational_catalog.json').write_text(json.dumps(portable(rows),indent=2))
 keys=['C','Cprime','bC','minus_Vark','half_mu21','Cov_kB','Cov_sDtk','Cov_sKt_inviscid','Cov_sKt_visc','Cov_sAdvk','netprime','bprime']
 for label,rr in [('prior40',[r for r in rows if r['family']=='prior40']),('all59',rows),('seven', [r for r in rows if posA(r)]),('Cinc',[r for r in rows if posC(r)])]:
  print('COUNTS',json.dumps(dict(group=label,n=len(rr),signs={k:{str(s):sum(r[k]['sign']==s for r in rr) for s in [-1,0,1,None]} for k in keys})),flush=True)
 for r in rows:
  if posA(r) or posC(r) and r['netprime']['sign']==1:print('WITNESS',json.dumps(portable(r)),flush=True)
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
   r=rows[ci[0]-1];w=cov_audit(tuple(r['abc']),r['h'],r['nu']);w['family']=r['family'];assert query(w);info['witness']=portable(w)
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()
