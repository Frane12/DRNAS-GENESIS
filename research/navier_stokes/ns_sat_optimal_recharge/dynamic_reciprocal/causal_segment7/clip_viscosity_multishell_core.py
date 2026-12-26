"""Exact clip curvature chain and scalar multi-shell endpoint finite audit."""
import fractions,itertools,json,pathlib,subprocess,sys,argparse,hashlib
F=fractions.Fraction
def shear(c,K,nu):
 d=F(-1);s=F(5);dp=-1-4*c;sp=-1;B=s*d*d/4
 Bx=F(1,4)*(sp*d*d+2*s*d*dp)
 Btime=-11*nu/4
 L=-nu*F(1,4)*(2*s*dp*dp+4*d*sp*dp)
 Bxx=(Btime-L)/nu
 f=K*B/(K+B);fp=K*K/(K+B)**2;fpp=-2*K*K/(K+B)**3
 g=B-f;gp=1-fp;gpp=-fpp
 assert 0<=fp*B<=f<=K and f+B-f==B
 ft=fp*Btime;fxx=fp*Bxx+fpp*Bx*Bx
 gt=gp*Btime;gxx=gp*Bxx+gpp*Bx*Bx
 Lf=fp*L-nu*fpp*Bx*Bx;Lg=gp*L-nu*gpp*Bx*Bx
 assert ft-nu*fxx==Lf and gt-nu*gxx==Lg and Lf+Lg==L and ft+gt==Btime and fxx+gxx==Bxx
 return dict(kind='shear',c=c,K=K,nu=nu,B=B,Bx=Bx,Btime=Btime,Bxx=Bxx,L=L,f=f,g=g,fp=fp,fpp=fpp,Lf=Lf,Lg=Lg,ft=ft,gt=gt)
def endpoint(alpha,N,K0,B):
 ks=[K0/F(2**(alpha*j)) for j in range(N)];fs=[k*B/(k+B) for k in ks]
 assert all(0<=f<=k for f,k in zip(fs,ks))
 z=sum(fs)
 if alpha:assert z<=K0/(1-F(1,2**alpha))
 else:assert z==N*K0*B/(K0+B)
 return dict(kind='scalar_endpoint',alpha=alpha,N=N,K0=K0,B=B,endpoint=z)
def portable(x):
 if isinstance(x,F):return str(x)
 if isinstance(x,dict):return {k:portable(v) for k,v in x.items()}
 return x
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--out');x=ap.parse_args()
 rows=[shear(c,K,nu) for c in map(lambda x:F(x,20),range(-10,11)) for K in map(F,(1,2,4,8)) for nu in (F(1,10),F(1))]+[endpoint(alpha,N,K0,B) for alpha in (0,1,2,3) for N in (1,2,4,8,16,32,64) for K0 in (F(1,2),F(1),F(2)) for B in (F(1),F(2))]
 queries={
 'clip_positive_corrected_negative_direct_and_negative_base':lambda r:r['kind']=='shear' and r['L']<0 and r['ft']<0 and r['Lf']>0,
 'clip_negative_corrected_negative_base':lambda r:r['kind']=='shear' and r['L']<0 and r['Lf']<0,
 'remainder_opposite_defect':lambda r:r['kind']=='shear' and r['Lf']>0 and r['Lg']<0,
 'clip_split_identity_violation_control':lambda r:r['kind']=='shear' and r['Lf']+r['Lg']!=r['L'],
 'alpha_zero_scalar_endpoint_gt10':lambda r:r['kind']=='scalar_endpoint' and r['alpha']==0 and r['endpoint']>10,
 'alpha_positive_scalar_geometric_bound_violation':lambda r:r['kind']=='scalar_endpoint' and r['alpha']>0 and r['endpoint']>r['K0']/(1-F(1,2**r['alpha'])),
 }
 for name,q in queries.items():
  g=[r for r in rows if q(r)]
  print('PANEL',json.dumps({'query':name,'qualifying':len(g),'total':len(rows),'first':portable(g[0]) if g else None}),flush=True)
 if not x.out:return
 o=pathlib.Path(x.out);o.mkdir(parents=True,exist_ok=True)
 (o/'rational_catalog.json').write_text(json.dumps([portable(r) for r in rows],indent=2))
 n=len(rows);bits=(n-1).bit_length();N=n+bits;dom=[tuple(range(1,n+1))]
 for i in range(1,n+1):dom.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,q in queries.items():
  good=[i+1 for i,r in enumerate(rows) if q(r)];gset=set(good)
  clauses=dom+[(-i,) for i in range(1,n+1) if i not in gset]
  for i in range(1,n+1):
   vals={i}|{-j for j in range(1,n+1) if j!=i}|{(n+j+1)*(1 if ((i-1)>>j)&1 else -1) for j in range(bits)}
   assert all(any(v in vals for v in c) for c in clauses)==(i in gset)
  cnf=o/(name+'.cnf');cert=o/(name+'.cert')
  cnf.write_text(f'p cnf {N} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','10','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=45)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if good else 'UNSAT')
  info=dict(query=name,qualifying=len(good),status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if good:
   ss=cert.read_text().split();assert ss[0]=='v';vals={int(s) for s in ss[1:] if int(s)}
   assert all((i in vals)!=(-i in vals) for i in range(1,N+1));assert all(any(v in vals for v in c) for c in clauses)
   chosen=[i for i in vals if 0<i<=n];assert len(chosen)==1 and chosen[0] in good
   r=rows[chosen[0]-1];w=shear(r['c'],r['K'],r['nu']) if r['kind']=='shear' else endpoint(r['alpha'],r['N'],r['K0'],r['B']);assert q(w)
   info['witness']=portable(w);(o/(name+'.witness.json')).write_text(json.dumps(portable(w),indent=2))
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()
