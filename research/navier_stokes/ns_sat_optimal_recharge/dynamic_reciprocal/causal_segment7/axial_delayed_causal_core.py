"""Native CORE selectors on exact 59 actual axial fields, with independent full Fourier time jets.
Finite-panel strict instantaneous signs establish a nonzero local interval, never an arbitrary long critical trajectory.
"""
from axial_pressure_covariance_core import *
def pp(r,k): return [F(x) for x in r[k]['poly']]
def gradp_axis(p):
 z={}
 for k,v in p.items():
  g=mul(scl(I,-k[0]),v)
  z[k[0]]=add(z.get(k[0],Z),g)
 return {k:v for k,v in z.items() if v!=Z}
def full_jet(r):
 abc=tuple(r['abc']);h=r['h'];nu=F(r['nu'])
 base=row(abc,h,nu)
 assert base and base['H']==F(r['H']) and base['H']>0
 U,V=base['r'],base['s'];q=U-V; assert q<0
 u=field(abc,h);N=conv(u,u);p=pressure(N);fN=projected(N);f=plus(fN,{k:tuple(scl(z,nu) for z in v) for k,v in lap(u).items()})
 Nt=plus(conv(f,u),conv(u,f));pt=pressure(Nt);ft=plus(projected(Nt),{k:tuple(scl(z,nu) for z in v) for k,v in lap(f).items()})
 # H = Zprime/2 for Z=||omega||²; all f and f_t frequencies, no cutoff.
 Hp=sum(sum(x*x for x in k)*normdot(v,v) for k,v in f.items())+sum(sum(x*x for x in k)*normdot(v,get(ft,k)) for k,v in u.items())
 Hp2=sum(sum(x*x for x in k)*normdot(v,get(N,k)) for k,v in f.items())+sum(sum(x*x for x in k)*normdot(v,get(Nt,k)) for k,v in u.items())-2*nu*sum(sum(x*x for x in k)**2*normdot(v,get(f,k)) for k,v in u.items())
 assert Hp==Hp2
 ax=axis(u);acc=apadd(gradp_axis(p),apscale(axis(lap(u)),nu));acc_t=apadd(gradp_axis(pt),apscale(axis(lap(f)),nu));Dacc=apadd(acc_t,prod(ax,der(acc)))
 du,dv=val(acc,1),val(acc,0);ddu,ddv=val(Dacc,1),val(Dacc,0)
 assert du==base['ap']+nu*base['lapU'] and dv==base['av']+nu*base['lapV']
 assert du-dv==base['qd']
 h0=lambda a:a**3/(a+1)
 h1=lambda a:2*a-1+1/(a+1)**2
 h2=lambda a:2-2/(a+1)**3
 K=F(13,4);dh=h0(U)-h0(V);dh1=h1(U)*du-h1(V)*dv;dh2=h2(U)*du*du+h1(U)*ddu-h2(V)*dv*dv-h1(V)*ddv
 B=K*dh*q;Bp=K*(dh1*q+dh*(du-dv));Bpp=K*(dh2*q+2*dh1*(du-dv)+dh*(ddu-ddv))
 assert B==base['soft']['B'] and Bp==base['soft']['Bprime'] and B>0
 b=[F(0),-2*q];bp=[F(0),-2*(du-dv),4*q*q];assert trim(bp)==trim(pp(r,'bprime'))
 # S=B/rho³. Multiply by rho³>0 before sign tests. Every power of b retains sign.
 Sp=padd([Bp],scale(b,3*B));Spp=padd([Bpp],scale(b,6*Bp),scale(pmul(b,b),9*B),scale(bp,3*B))
 # Independent derivative via S=k Ce b²/rho; equivalent to stock force plus geometry.
 # Direct force terms from true endpoint acceleration; no separate normalisation cost counted.
 Xi=pp(r,'net');Xip=pp(r,'netprime');Cp=pp(r,'Cprime');C=pp(r,'C')
 assert trim(padd(scale(pmul(b,b),F(1,2)),Xi,pp(r,'b_visc')))==trim(bp)
 return dict(abc=list(abc),h=h,nu=str(nu),H=str(base['H']),Hp=str(Hp),q=str(q),U=str(U),V=str(V),B=str(B),Bp=str(Bp),Bpp=str(Bpp),du=str(du),dv=str(dv),ddu=str(ddu),ddv=str(ddv),
   Xi=pack(Xi),Xip=pack(Xip),C=pack(C),Cp=pack(Cp),Sp=pack(Sp),Spp=pack(Spp),radial=pack(scale(b,3*B)),force=pack([Bp]),bprime=pack(bp))
def main():
 ap=argparse.ArgumentParser();ap.add_argument('catalog');ap.add_argument('--out',required=True);a=ap.parse_args();out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
 source=json.loads(pathlib.Path(a.catalog).read_text());assert len(source)==59
 rows=[full_jet(r) for r in source]
 sig=lambda r,k:r[k]['sign']
 delay=lambda r:sig(r,'Xi')==-1 and sig(r,'Sp')==1
 fall=lambda r:delay(r) and sig(r,'Xip')==-1
 grow=lambda r:fall(r) and sig(r,'Spp')==1
 hp=lambda r:F(r['Hp'])>0
 cov=lambda r:sig(r,'C')==1 and sig(r,'Cp')==1
 queries={
  'aQnegative_Spositive':delay,
  'aQnegative_falling_Spositive':fall,
  'aQnegative_falling_Spositive_accelerating':grow,
  'aQnegative_falling_Spositive_accelerating_Hprimepositive':lambda r:grow(r) and hp(r),
  'aQnegative_Spositive_Hprimepositive':lambda r:delay(r) and hp(r),
  'aQnegative_Spositive_C_Cprimepositive':lambda r:delay(r) and cov(r),
  'aQnegative_falling_Spositive_accelerating_C_Cprimepositive':lambda r:grow(r) and cov(r),
  'aQnegative_Spositive_force_negative_radial_support':lambda r:delay(r) and sig(r,'force')==-1 and sig(r,'radial')==1,
 }
 (out/'rational_delay_catalog.json').write_text(json.dumps(portable(rows),indent=2))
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
   r=rows[ci[0]-1];w=cov_audit(tuple(r['abc']),r['h'],F(r['nu']));w=full_jet(w);assert query(w) and w==r
   # Only finite-point exact signs, not derivative-based estimate of a long physical trajectory.
   (out/(name+'.witness.json')).write_text(json.dumps(portable(w),indent=2))
   info['witness']={k:w[k] for k in ['abc','h','nu','H','Hp']};info['sign_values']={k:w[k]['preview'] for k in ['Xi','Xip','C','Cp','Sp','Spp','force','radial']}
  print('CORE_RESULT',json.dumps(info),flush=True)
 for r in rows:
  if delay(r):
   print('DELAY_ROW',json.dumps({**{k:r[k] for k in ['abc','h','nu','H','Hp']},**{k:r[k]['preview'] for k in ['Xi','Xip','C','Cp','Sp','Spp','force','radial']}}),flush=True)
if __name__=='__main__':main()
