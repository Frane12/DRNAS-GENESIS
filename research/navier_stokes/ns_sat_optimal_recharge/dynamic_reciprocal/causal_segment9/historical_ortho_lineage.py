"""Read-only native full-field spectral moments; no interpolation of missing states."""
import argparse,json,math
from pathlib import Path
import numpy as np
import compact_evolve as C
E0=50.005008;Z0=1348.250064;NU=1e-8
def main(a):
 root=Path(a.root);terminal=json.loads(next(root.rglob('terminal.json')).read_text());assert terminal['anchor_sha256']==a.start_sha
 hist=[x for x in terminal['rows'] if x['t']<=a.end+1e-12];assert abs(hist[-1]['t']-a.end)<1e-12
 f=next(root.rglob(f"state_{int(hist[-1]['step']):06d}.npz"));assert C.sha(f)==a.end_sha
 rows=[];skipped=[]; g=None; u=du=None
 for p in sorted(root.rglob('state_*.npz')):
  meta=json.loads(p.with_suffix('.json').read_text());t=meta['row']['t']
  if t>a.end+1e-12:continue
  if t>=.08595-1e-12:continue # handled by direct primary audit
  assert C.sha(p)==meta['checkpoint_sha256']
  with np.load(p) as z:n=int(z['n'])
  if g is None:
   g=C.Compact(n,a.work,1); budget=g.budget();print('PREFLIGHT',budget,flush=True)
   if not budget['allowed']:raise RuntimeError('resource preflight')
   u=g.vector('u');du=g.vector('du')
  assert g.n==n
  g.load(p,u)
  try:g.rhs_into(u,du)
  except (C.ResourceStop,MemoryError,OSError) as exc:skipped.append(dict(t=t,status=str(exc)));continue
  U=Z=A=B=C4=PN0=P=GA=Eprime=Zprime=Aprime=Bprime=0.
  for sl in g.chunks():
   k=g.q[sl];w=g.weight[sl];x=u[:,sl];N=du[:,sl]+NU*k*x
   e=np.sum(abs(x)**2,axis=0)*w;ip=np.sum((x.conj()*N).real,axis=0)*w;ipd=np.sum((x.conj()*du[:,sl]).real,axis=0)*w
   U+=float(np.sum(e));Z+=float(np.sum(k*e));A+=float(np.sum(k*k*e));B+=float(np.sum(k**3*e));C4+=float(np.sum(k**4*e))
   PN0+=float(np.sum(ip));P+=float(np.sum(k*ip));GA+=float(np.sum(k*k*ip))
   Eprime+=float(np.sum(ipd));Zprime+=2*float(np.sum(k*ipd));Aprime+=2*float(np.sum(k*k*ipd));Bprime+=2*float(np.sum(k**3*ipd))
  assert abs(PN0)<1e-7*max(1.,abs(P)); assert abs(Z-meta['row']['Z'])<1e-8*Z
  m=A/Z;c=Z/U;d=m-c;V=B/A-m
  if d<=1e-12*max(1.,m):skipped.append(dict(t=t,status='degenerate Delta'));continue
  ell=m*(1+V/d);pi=c*m*V/d;J=GA-ell*P;D=GA/A-P/Z-NU*V;common=(V/d)*(P/Z-NU*d)
  N2=R2=Jdir=0.
  for sl in g.chunks():
   k=g.q[sl];w=g.weight[sl];x=u[:,sl];N=du[:,sl]+NU*k*x;pol=k*k-ell*k+pi
   N2+=float(np.sum(abs(N)**2*w));R2+=float(np.sum(abs(x)**2*w*pol*pol));Jdir+=float(np.sum((x.conj()*N).real*w*pol))
  assert abs(Jdir-J)<1e-8*max(1.,abs(J),abs(GA));assert abs(R2-(C4-ell*B+pi*A))<1e-8*R2
  assert abs(D-(J/A+common))<1e-8*max(1.,abs(D))
  mp=(Aprime-m*Zprime)/Z;cp=(Zprime-2*c*Eprime)/U;dp=mp-cp;Vp=Bprime/A-B*Aprime/A**2-mp
  JE1=A*V;JE2=Z*d*d;JE1p=Aprime*V+A*Vp;JE2p=Zprime*d*d+2*Z*d*dp
  M=max(Z,meta.get('recordM',Z));X=M/Z0;QJ=2*E0**2*A/(M*(U/2)*Z0)
  row=dict(t=t,n=n,source_sha=meta['checkpoint_sha256'],E=U/2,Z=Z,A=A,B=B,C4=C4,P=P,GA=GA,m=m,c=c,Delta=d,V=V,ell=ell,pi=pi,J=J,J_direct=Jdir,R2=R2,phase_native=Jdir/math.sqrt(N2*R2),ellP=ell*P,D=D,J_over_A=J/A,common=common,JE1=JE1,JE2=JE2,JE1prime=JE1p,JE2prime=JE2p,M_segment_sampled_lower=M,QJ_sampled=QJ,X_sampled=X)
  row.update(weighted_J=J/A/X*(QJ>.5),weighted_common=common/X*(QJ>.5),weighted_D=D/X*(QJ>.5))
  rows.append(row);print('HIST_ORTHO_POINT',json.dumps(row),flush=True)
  Path('historical_ortho.json').write_text(json.dumps(dict(rows=rows,skipped=skipped),indent=2))
 keys=['weighted_J','weighted_common','weighted_D'];I={k:sum((y['t']-x['t'])*(x[k]+y[k])/2 for x,y in zip(rows,rows[1:])) for k in keys}
 out=dict(rows=rows,skipped=skipped,source_start_sha=a.start_sha,source_end_sha=a.end_sha,accepted_logged_rows=len(hist),actual_fields=len(rows),sparse_quadrature=I)
 Path('historical_ortho.json').write_text(json.dumps(out,indent=2));print('HIST_ORTHO_SUMMARY',json.dumps(out),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--end',type=float,required=True);p.add_argument('--start-sha',required=True);p.add_argument('--end-sha',required=True);p.add_argument('--work',default='mapped');main(p.parse_args())
