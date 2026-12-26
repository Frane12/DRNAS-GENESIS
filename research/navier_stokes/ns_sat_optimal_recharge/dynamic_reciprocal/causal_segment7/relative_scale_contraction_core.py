"""Exact actual adaptive source-radius ratio diagnostics for axial CORE fields.
No CDCL fallback; finite initial panel and strict local continuation signs only.
Global Z=||omega||², A2=||Delta u||², H=Z'/2. Raw pair Bp is not the matched residual.
"""
from axial_pressure_covariance_core import *
def vm(A,c):return {k:tuple(scl(z,c) for z in v) for k,v in A.items() if c}
def vadd(*xx):
 z={}
 for x in xx:z=plus(z,x)
 return z
def nder(A,B):return vadd(conv(A,B),conv(B,A))
def pairprod(A,B,j=0):
 return sum(sum(x*x for x in k)**j*normdot(v,get(B,k)) for k,v in A.items())
def h(s):return s**3/(s+1)
def hp(s):return 2*s-1+1/(s+1)**2
def data(abc,hel):
 nu=F(1,1000);r=row(tuple(abc),hel,nu);assert r and r['H']>0 and r['q']<0
 u=field(tuple(abc),hel);N=projected(conv(u,u));L=lap(u)
 assert all(dot(k,v)==Z for k,v in u.items())
 for k,v in u.items():assert u[tuple(-x for x in k)]==tuple((z[0],-z[1]) for z in v)
 # full second time derivative coefficients for amplitude-rescaled initial field at fixed nu.
 G3=projected(nder(N,u));G2=vadd(projected(nder(L,u)),lap(N));G1=lap(L)
 Z0=pairprod(u,u,1);A20=pairprod(u,u,2);P0=pairprod(u,N,1);C4=pairprod(u,N,2);A30=pairprod(u,u,3)
 assert P0==r['P'] and A20==r['D']/nu
 return r,u,N,L,G3,G2,G1,Z0,A20,P0,C4,A30
def audit(base,A,nu=F(1,1000)):
 r,u,N,L,G3,G2,G1,Z0,A20,P0,C4,A30=base
 v=vm(u,A);f=vadd(vm(N,A*A),vm(L,nu*A));ft=vadd(vm(G3,A**3),vm(G2,nu*A*A),vm(G1,nu*nu*A))
 Zz=A*A*Z0;A2=A*A*A20;P=A**3*P0;D=nu*A2;H=P-D
 Zp=2*H;A2p=2*(A**3*C4-nu*A*A*A30)
 assert Zp==2*pairprod(v,f,1) and A2p==2*pairprod(v,f,2)
 Zpp=2*(pairprod(f,f,1)+pairprod(v,ft,1));A2pp=2*(pairprod(f,f,2)+pairprod(v,ft,2))
 # At t=0 Q=1, M=Zinitial. For H>0 a right interval is strictly increasing record.
 ratio2=1/A2+1/Zz**3;ln=3*Zp/Zz-A2p/A2
 ratio2p=ln/A2
 ratio2pp=(ln*ln+3*(Zpp/Zz-(Zp/Zz)**2)-(A2pp/A2-(A2p/A2)**2))/A2
 cand2p=-A2p/A2**2-3*Zp/Zz**4
 U,V=A*r['r'],A*r['s'];q0=U-V;ap,av=A*A*r['ap'],A*A*r['av'];K=F(13,4)
 Bp=K*((hp(U)*ap-hp(V)*av)*q0+(h(U)-h(V))*(ap-av))
 # homogeneous high-speed limit of soft cap: same sign if strict full positive.
 Bp_full=K*((2*U*ap-2*V*av)*q0+(U*U-V*V)*(ap-av))
 assert Bp_full==A**4*r['full']['Bp']
 if A==1:assert Bp==r['soft']['Bp']
 ld=(ratio2p/ratio2-3*Zp/Zz)/2
 ldd=(ratio2pp/ratio2-(ratio2p/ratio2)**2-3*(Zpp/Zz-(Zp/Zz)**2))/2
 sigma=-ld;sigmap=-ldd;chi=(ldd+ld**2)/sigma**2 if sigma else None
 if sigma:assert sigmap==(1-chi)*sigma**2
 return dict(sigma=sigma,sigma_prime=sigmap,chi_rel=chi,abc=list(r['abc']),h=r['h'],amp=A,nu=nu,Z=Zz,A2=A2,P=P,D=D,H=H,Hp=Zpp/2,A2p=A2p,A2pp=A2pp,Zp=Zp,Zpp=Zpp,
             Bp=Bp,Bp_full=Bp_full,ratio2=ratio2,ratio2p=ratio2p,ratio2pp=ratio2pp,log_ratio2p=ln,candidate2p=cand2p,Q0=F(1),U=U,V=V,q=q0,
             record_growth=Zp/Zz,palin_growth=A2p/A2,mode_counts=[len(v),len(f),len(ft)])
def main():
 ap=argparse.ArgumentParser();ap.add_argument('catalog');ap.add_argument('--out',required=True);a=ap.parse_args();out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
 source=json.loads(pathlib.Path(a.catalog).read_text());assert len(source)==59
 rows=[]
 for r in source:
  z=data(tuple(r['abc']),r['h'])
  for A in [F(1),F(2),F(4),F(8)]:
   w=audit(z,A);rows.append(w)
   print('RADIUS_ROW',json.dumps(portable(w)),flush=True)
 assert len(rows)==236
 (out/'adaptive_radius_panel.json').write_text(json.dumps(portable(rows),indent=2))
 active=lambda r:r['H']>0 and r['Bp']>0
 adverse=lambda r:active(r) and r['ratio2']<1
 fall=lambda r:adverse(r) and r['ratio2p']<0
 queries={
 'chi_nonpositive':lambda r:active(r) and r['sigma']>0 and r['chi_rel']<=0,
 'chi_middle':lambda r:active(r) and r['sigma']>0 and 0<r['chi_rel']<1,
 'chi_at_least_one':lambda r:active(r) and r['sigma']>0 and r['chi_rel']>=1,
 'zero_sigma':lambda r:active(r) and r['sigma']==0,
 'positive_sigma_above_four':lambda r:active(r) and r['sigma']>4 and r['chi_rel']<0,
 'chi_below_minus_800':lambda r:active(r) and r['sigma']>0 and r['chi_rel']<-800,
 'near_zero_contraction_curvature':lambda r:active(r) and r['sigma']>0 and r['chi_rel']>F(-33),
 'unit_amplitude_positive_pressure_accelerated_contraction':lambda r:active(r) and r['amp']==1 and r['sigma']>0 and r['chi_rel']<0,
 }
 n=len(rows);bits=(n-1).bit_length();N=n+bits;dom=[tuple(range(1,n+1))]
 for i in range(1,n+1):dom.extend((-i,(n+j+1)*(1 if ((i-1)>>j)&1 else -1)) for j in range(bits))
 for name,query in queries.items():
  ids=[i+1 for i,r in enumerate(rows) if query(r)];gset=set(ids);cl=dom+[(-i,) for i in range(1,n+1) if i not in gset]
  cnf=out/(name+'.cnf');cert=out/(name+'.cert');cnf.write_text(f'p cnf {N} {len(cl)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in cl))
  result=subprocess.run([sys.executable,'runtime/core/run.py',str(cnf),str(cert),'--seconds','15','--audit-seconds','20','--mode','default'],text=True,capture_output=True,timeout=60)
  ans=json.loads(result.stdout);assert result.returncode==0 and ans['status']==('SAT' if ids else 'UNSAT')
  info=dict(query=name,qualifying=len(ids),status=ans['status'],native=ans,cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
  if ids:
   ss=cert.read_text().split();vals={int(s) for s in ss[1:] if int(s)}
   assert ss[0]=='v' and all((i in vals)!=(-i in vals) for i in range(1,N+1)) and all(any(v in vals for v in c) for c in cl)
   chosen=[i for i in vals if 0<i<=n];assert len(chosen)==1 and chosen[0] in gset
   r=rows[chosen[0]-1];w=audit(data(tuple(r['abc']),r['h']),r['amp'],r['nu']);assert w==r and query(w);info['witness']=portable(w)
  print('CORE_RESULT',json.dumps(info),flush=True)
if __name__=='__main__':main()
