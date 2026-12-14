"""Independent adjoint replay: full vs Galerkin curvature at same saved field."""
import json,sys,numpy as np
from composite import Grid,resize,ROOT,CUTS

def audit(tag):
 s=json.loads((ROOT/(tag+'.json')).read_text())['summary'];n=s['n'];g=Grid(n,s['nu']);p=Grid(2*n,s['nu'],True)
 with np.load(ROOT/(tag+'_fields.npz')) as d: v=d['final']
 u=resize(v,2*n);ng=resize(g.nl(v),2*n);N=p.adv(u);R=N-ng;L=-p.r2*u
 A=p.grad(u);vel=p.re(u);DR=p.dnl_adv(u,R);DL=p.dnl_adv(u,L);DG=p.dnl_adv(u,ng);DN=p.dnl_adv(u,N)
 # full vs retained viscous source evaluated independently
 dlG=resize(g.dnl_adv(v,-g.r2*v),2*n)
 outside=~np.all(3*np.abs(p.k)<n,axis=0); rows=[]
 for name,w in [('energy',np.ones_like(p.r)),('enstrophy',p.r2),('critical',p.r)]+[(f'H{int(k)}',p.m(k)) for k in CUTS]+[(f'RAW{int(k)}', np.clip((p.r2/k**2-1)/3,0,1)-(p.r>=k/2)/16) for k in CUTS]:
  Wu=w*u; G=p.proj(p.ft(np.einsum('j...,ij...->i...',vel,p.grad(Wu))-np.einsum('ji...,j...->i...',A,p.re(Wu))))*outside
  a=p.ip(R,R,w);b=p.ip(R,G);direct=p.ip(Wu,DR);jf=p.ip(N,N,w)+p.ip(Wu,DN);jg=p.ip(ng,ng,w)+p.ip(Wu,DG);kv=p.ip(L,N,w)+p.ip(Wu,DL);kg=p.ip(L,ng,w)+p.ip(Wu,dlG);bnd=np.sqrt(p.ip(R,R)*p.ip(G,G));
  # Alternative exact cancellation: Jdiff=<R,WR+G> (no subtraction in norm).
  net=p.ip(R,w*R+G);netcap=np.sqrt(p.ip(R,R)*p.ip(w*R+G,w*R+G));
  row=dict(weight=name,Jfull=jf,Jgal=jg,square=a,feedback=b,direct_feedback=direct,adjoint_defect=abs(b-direct),split_defect=abs(jf-jg-net),K_defect=abs(kv-kg),net=net,netcap=float(netcap),separate_cap=float(abs(a)+bnd))
  assert max(row['adjoint_defect'],row['split_defect'],row['K_defect'])<1e-8*max(1,abs(jf),abs(jg),abs(a),abs(b),abs(kv));assert abs(net)<=netcap+1e-9;rows.append(row)
 return dict(tag=tag,rows=rows)
if __name__=='__main__':
 out=[audit(x) for x in sys.argv[1:]];(ROOT/'adjoint_audit.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
