"""Exact actual Fourier witness for minimal movement cost and delayed quadratic critical recharge."""
from axial_pressure_covariance_core import *
def ap_axis(p):
 z={}
 for k,v in p.items():
  g=mul(scl(I,-k[0]),v);z[k[0]]=add(z.get(k[0],Z),g)
 return {k:v for k,v in z.items() if v!=Z}
def witness(abc,h,nu=F(1,1000)):
 u=field(abc,h);N=conv(u,u);p=pressure(N);P=sum(sum(j*j for j in k)*normdot(U,get(N,k)) for k,U in u.items());A2=sum(sum(j*j for j in k)**2*normdot(U,U) for k,U in u.items());H=P-nu*A2
 assert all(dot(k,v)==Z for k,v in u.items())
 for k,v in u.items():
  assert u[tuple(-x for x in k)]==tuple((z0[0],-z0[1]) for z0 in v)
  for ax in (1,2):
   kk=list(k);kk[ax]=-kk[ax];vv=list(v);vv[ax]=scl(vv[ax],-1);assert u[tuple(kk)]==tuple(vv)
 # Rebuild p from quadratic grad-velocity contraction, not projected tangent.
 pd={}
 for k,U in u.items():
  for l,V in u.items():
   m=tuple(a+b for a,b in zip(k,l));pd[m]=add(pd.get(m,Z),scl(mul(dot(k,V),dot(l,U)),-1))
 assert pd[(0,0,0)]==Z
 pd={k:scl(v,F(1,sum(j*j for j in k))) for k,v in pd.items() if any(k) and v!=Z}
 assert pd==p
 U,V=val(axis(u),1),val(axis(u),0);assert U>0 and V>0
 q=U-V;ap,av=val(ap_axis(p),1),val(ap_axis(p),0);lu,lv=val(axis(lap(u)),1),val(axis(lap(u)),0)
 du,dv=ap+nu*lu,av+nu*lv;qd=du-dv;K=F(13,4)
 h0=lambda a:a**3/(a+1)
 h1=lambda a:2*a-1+1/(a+1)**2
 Dh=h0(U)-h0(V);B=K*Dh*q;Bp=K*((h1(U)*du-h1(V)*dv)*q+Dh*qd)
 b=[F(0),-2*q];Sp=padd([Bp],scale(b,3*B));J=(U+V)*q*q
 Zp2=2*K*h1(U)*qd*qd if q==0 else None  # rho³ S″ at exact no relative movement
 if q==0:assert B==Bp==J==0 and sign(Sp)==0
 if q<0:assert B>0 and J>0
 ratio=scale(Sp,1/J) if J>0 else None
 return dict(abc=list(abc),h=h,nu=nu,U=U,V=V,q=q,P=P,A2=A2,H=H,pressure_U=ap,pressure_V=av,lapU=lu,lapV=lv,qprime=qd,J=J,B=B,Sp=pack(Sp),zero_movement_Spp=Zp2,ratio=None if ratio is None else pack(ratio))
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);a=ap.parse_args();out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
 seeds=[(2,-2,2,2),(2,-1,2,0),(1,-3,3,1),(3,2,3,0),(-3,0,1,0),(2,-3,0,3),(2,0,2,0)]
 rows=[]
 for abc in seeds:
  b,c,e,f=abc;h=b+e-c-f
  for delta in [F(0), F(1,100),F(1,10000),F(1,1000000),F(1,100000000)]:
   r=witness(abc,F(h)-delta);rows.append(r)
   print('MOVEMENT_ROW',json.dumps(portable({k:r[k] for k in ['abc','h','q','P','A2','H','pressure_U','pressure_V','lapU','lapV','qprime','J','zero_movement_Spp']} | {'Sp':r['Sp']['preview'],'ratio':None if r['ratio'] is None else r['ratio']['preview']})),flush=True)
 x=rows[0];assert x['U']==x['V']==8 and x['P']==4 and x['A2']==63 and x['H']==F(3937,1000) and x['pressure_U']==-16 and x['pressure_V']==F(184,15) and x['lapU']==-16 and x['lapV']==-12 and x['qprime']==F(-21203,750)
 queries={
  'zero_movement_positive_H_nonzero_acceleration':lambda r:r['q']==0 and r['H']>0 and r['qprime']!=0,
  'zero_movement_positive_H_compressive_acceleration':lambda r:r['q']==0 and r['H']>0 and r['qprime']<0,
  'zero_movement_positive_H_positive_second_derivative':lambda r:r['q']==0 and r['H']>0 and r['zero_movement_Spp']>0,
  'zero_movement_positive_first_derivative':lambda r:r['q']==0 and r['Sp']['sign']==1,
  'small_movement_positive_H_critical_production_ratio_over_million':lambda r:r['q']<0 and r['H']>0 and r['ratio']['exact'][0]>10**6,
  'small_movement_positive_H_ratio_over_billion':lambda r:r['q']<0 and r['H']>0 and r['ratio']['exact'][0]>10**9,
 }
 (out/'movement_catalog.json').write_text(json.dumps(portable(rows),indent=2))
 n=len(rows);bits=(n-1).bit_length();N=n+bits;dom=[tuple(range(1,n+1))]
 for i in range(1,n+1):dom.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,query in queries.items():
  good=[i+1 for i,r in enumerate(rows) if query(r)];gset=set(good);clauses=dom+[(-i,) for i in range(1,n+1) if i not in gset]
  cnf=out/(name+'.cnf');cert=out/(name+'.cert');cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=60)
  (out/(name+'.core.json')).write_text(result.stdout)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT'),(name,ans)
  info=dict(query=name,qualifying=len(good),total=n,status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1)) and all(any(v in vals for v in cl) for cl in clauses)
   ci=[i for i in vals if 0<i<=n];assert len(ci)==1 and ci[0] in good
   r=rows[ci[0]-1];w=witness(tuple(r['abc']),r['h'],r['nu']);assert w==r and query(w)
   info['witness']={k:portable(w[k]) for k in ['abc','h','H','q','qprime','J','zero_movement_Spp']};info['ratio']=None if w['ratio'] is None else w['ratio']['preview']
   (out/(name+'.witness.json')).write_text(json.dumps(portable(w),indent=2))
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()
