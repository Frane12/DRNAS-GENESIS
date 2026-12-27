#!/usr/bin/env python3
"""C12 passive history continuation from actual pilot anchors, full IBP diagnostics retroactively on archived snapshots.
No future u evolution before admitted horizon, no resetting passive omega."""
import argparse,json,math,hashlib
from pathlib import Path
import numpy as np
from CORE_four_mode_passive_pressure_full_IBP import mesh,ft,project,embed,canonical,curl,cross,real,adv,diagnostic
import CORE_four_mode_passive_pressure_full_IBP as D
def main():
 a=argparse.ArgumentParser();a.add_argument('--seed',required=True);a.add_argument('--N',type=int,required=True);a.add_argument('--dt',type=float,required=True);a.add_argument('--T',type=float,default=.6);a.add_argument('--out',required=True);a.add_argument('--prior');a.add_argument('--sample-step',type=float,default=.05);a=a.parse_args()
 seed=json.load(open(a.seed));assert canonical(seed['modes'])==seed['field_sha']=='01999ff7bb6a215c032b50170a39c412b679b0fb715f183c55061d5bf16e38cd'
 D.EPS=1/16;D.MOVING_CORE_GATE=False;N=a.N;K=(N-1)//3;ks,q=mesh(N);mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(k)<=K for k in ks)));nu=.0002
 grid=max((128 if N>=48 else 96),((6*K+1+15)//16)*16)
 out=Path(a.out);out.mkdir(exist_ok=True,parents=True);fields=out/'fields';fields.mkdir(exist_ok=True);rows=[];T0=0.;base=0
 if a.prior:
  old=json.load(open(a.prior));assert old['seed']==seed['field_sha'] and old['N']==N and old['dt']==a.dt and old['nu']==nu;T0=old['T'];base=round(T0/a.dt)
  # Recompute only diagnostics on actual old saved fields; no PDE restart or state replacement.
  for row in old['rows']:
   path=fields/row['field_file']
   with open(path,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['field_sha']
   with np.load(path) as a0:uv,ov=a0['uh'],a0['omega_o']
   if 'Jraw_IBP' in row['pressure']['total']:d=row
   else:
    d=diagnostic(uv,ov,N,K,row['t'],nu,grid);d.update(field_sha=row['field_sha'],field_file=row['field_file'],reconstructed_original_sample=True)
   rows.append(d)
  print('C12_PASSIVE_OWN_ANCHOR_VERIFIED',N,a.dt,T0,rows[-1]['field_sha'],flush=True)
 else:uv=embed(seed['modes'],N);ov=curl(uv,ks)
 def rhs(v,o):
  u=real(v);n=project(ft(cross(u,real(curl(v,ks)))),ks,q);p=-adv(u,o,ks);n[:,~mask]=0.;p[:,~mask]=0.;return n-nu*q*v,p-nu*q*o
 n=round((a.T-T0)/a.dt);stride=round(a.sample_step/a.dt);assert n%stride==0 and abs(n*a.dt-(a.T-T0))<1e-12
 dense=(old.get('dense',[]) if a.prior else [])
 def tail(x):
  x=np.sum(abs(x)**2,axis=0);edge=(abs(ks[0])>=K-1)|(abs(ks[1])>=K-1)|(abs(ks[2])>=K-1);return float(np.sum(q*q*x*edge)/max(np.sum(q*q*x),1e-300))
 for i in range(n+1):
  t=T0+i*a.dt
  cfl=a.dt*float(np.max(np.sqrt(np.sum(real(uv)**2,axis=0))))*N/(2*np.pi);tu,to=tail(uv),tail(ov);assert cfl<.2 and max(tu,to)<1e-6,(t,cfl,tu,to)
  if not dense or t>dense[-1]['t']+1e-13:dense.append(dict(t=t,cfl=cfl,u_H2_edge=tu,omega_o_H2_edge=to))
  if i%stride==0 and (i>0 or not a.prior):
   d=diagnostic(uv,ov,N,K,t,nu,grid);path=fields/f'state_{base+i:06d}.npz';np.savez_compressed(path,uh=uv,omega_o=ov,t=t,N=N,dt=a.dt)
   with open(path,'rb') as f:d['field_sha']=hashlib.file_digest(f,'sha256').hexdigest()
   d['field_file']=path.name;rows.append(d);print('C12_PASSIVE_FULL_IBP_SAMPLE',json.dumps(d),flush=True)
   json.dump(dict(seed=seed['field_sha'],N=N,dt=a.dt,nu=nu,T=t,T0=T0,rows=rows,dense=dense),open(out/'report.json','w'),sort_keys=True)
  if i==n:break
  st=(uv,ov);k1=rhs(*st);k2=rhs(*(v+a.dt*k/2 for v,k in zip(st,k1)));k3=rhs(*(v+a.dt*k/2 for v,k in zip(st,k2)));k4=rhs(*(v+a.dt*k for v,k in zip(st,k3)))
  uv,ov=[v+a.dt*(x+2*y+2*z+w)/6 for v,x,y,z,w in zip(st,k1,k2,k3,k4)];uv=project(uv,ks,q);uv[:,~mask]=0.;ov[:,~mask]=0.;assert np.isfinite(ov).all()
if __name__=='__main__':main()
