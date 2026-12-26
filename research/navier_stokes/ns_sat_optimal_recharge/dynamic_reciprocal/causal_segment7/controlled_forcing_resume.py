#!/usr/bin/env python3
"""Paired periodic TG controlled forcing test. Same initial field and fixed nu.
Force is prescribed, constant in time; not feedback and not an imposed solution.
Full projected NS within resolved Galerkin support, strict stage/endpoint gates."""
import argparse,csv,json,math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tg_causal_verification'))
from pseudo_tg import Grid,initial,atomic_json,pad_state
NU=.04;GATE=1e-4;CFL=.35
def run(a):
 out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
 g=Grid(a.n);u=initial(g);f=a.gamma*u.copy();u0=u.copy()
 E0,Z0,D0,_,_=g.stats(u,NU);assert abs(E0-.125)<1e-13 and abs(Z0-.75)<1e-13 and abs(D0-.09)<1e-13
 t0=loss0=work0=0.
 if a.resume:
  with np.load(a.resume,allow_pickle=False) as src:
   old=Grid(int(src['n']));assert g.n>=old.n and old.K==int(src['K']) and float(src['nu'])==NU and float(src['gamma'])==a.gamma
   original=src['u0_rfft'];oldf=src['f_rfft'];assert np.max(abs(pad_state(original,old,g.n)-u0))<1e-12 and np.max(abs(pad_state(oldf,old,g.n)-f))<1e-12
   u=pad_state(src['u_rfft'],old,g.n);t0=float(src['t']);loss0=float(src['loss']);work0=float(src['force_work'])
  assert abs(t0-1.)<1e-12
 low=g.k2<=3;assert np.max(abs(f*(~low)))<1e-14
 def tangent(v):
  b,phys,om=g.nonlinear(v);w=b-NU*g.k2*v+f
  return w,float(g.K*np.sum(np.max(abs(phys),axis=(1,2,3))))
 def safe(v,cfl=0):
  E,Z,D,tz,td=g.stats(v,NU)
  return np.isfinite([E,Z,D,tz,td,cfl]).all() and td<=GATE and cfl<=CFL
 def energy_rates(v):
  z=g.ip(v,g.k2*v);work=g.ip(v,f)
  return NU*z,work
 def diag(t,j,loss,work,why):
  E,Z,D,tz,td=g.stats(u,NU)
  b,phys,om=g.nonlinear(u);acc=g.k2*u;w=b-NU*acc+f;bp=g.tangent_nl(u,w,phys,om)
  P=g.ip(acc,b);FZ=g.ip(acc,f);W=g.ip(u,f)
  Hi=P-D;H=Hi+FZ;Hp=g.ip(g.k2*w,b)+g.ip(acc,bp)-2*NU*g.ip(acc,g.k2*w)+g.ip(g.k2*w,f)
  Tl=g.ip(u*low,b);Th=g.ip(u*(~low),b)
  El=.5*g.ip(u*low,u);Zl=g.ip(u*low,acc)
  high_force=g.ip(u*(~low),f)
  assert abs(Tl+Th)<1e-10*max(1,abs(Tl),abs(Th))
  assert abs(g.ip(u,w)-(-NU*Z+W))<1e-10*max(1,abs(W),NU*Z)
  assert abs(g.ip(acc,w)-H)<1e-10*max(1,abs(H))
  assert abs(high_force)<1e-12
  d=dict(t=t,step=j,n=g.n,dt=a.dt,nu=NU,gamma=a.gamma,E=E,Z=Z,P=P,D=D,H_internal=Hi,H_total=H,Hprime_total=Hp,force_enstrophy=FZ,force_work=W,
         E_dot=-NU*Z+W,low_E=El,high_E=E-El,low_Z=Zl,high_Z=Z-Zl,transfer_low=Tl,transfer_high=Th,transfer_defect=Tl+Th,
         low_Edot=Tl-NU*Zl+W,high_Edot=Th-NU*(Z-Zl),tailD=td,tailZ=tz,energy_dissipated=loss,force_work_cumulative=work,
         energy_residual=E-E0+loss-work,reason=why)
  return d
 def checkpoint(row):
  np.savez_compressed(out/('field_%06d.npz'%row['step']),u_rfft=u,u0_rfft=u0,f_rfft=f,t=row['t'],n=g.n,K=g.K,nu=NU,gamma=a.gamma,dt=a.dt,
                       loss=row['energy_dissipated'],force_work=row['force_work_cumulative'])
 rows=[];crossings=[];last=0;t=t0;loss=loss0;work=work0;reason='target';max_tail=0.;maxCFL=0.
 target=round((a.T-t0)/a.dt);stride=round(.02/a.dt);snap=round(1./a.dt)
 assert abs(t0+target*a.dt-a.T)<1e-12 and abs(stride*a.dt-.02)<1e-12
 d=diag(t0,0,loss,work,'anchor');rows.append(d);checkpoint(d);prev=d
 if not a.resume:assert abs(d['H_total']-(-.09+a.gamma*.75))<1e-12 and abs(d['E_dot']-(-.03+a.gamma*.25))<1e-12
 print('FORCED_LEDGER',json.dumps(d),flush=True)
 for j in range(1,target+1):
  h=a.dt
  k1,c1=tangent(u);y2=u+.5*h*k1
  if not safe(y2,h*c1):reason='stage2 spectral/CFL gate';break
  k2,c2=tangent(y2);y3=u+.5*h*k2
  if not safe(y3,h*max(c1,c2)):reason='stage3 spectral/CFL gate';break
  k3,c3=tangent(y3);y4=u+h*k3
  if not safe(y4,h*max(c1,c2,c3)):reason='stage4 spectral/CFL gate';break
  k4,c4=tangent(y4);cand=g.project(u+h/6*(k1+2*k2+2*k3+k4))*g.mask
  cc=h*max(c1,c2,c3,c4)
  if not safe(cand,cc):reason='endpoint spectral/CFL gate';break
  rates=[energy_rates(v) for v in (u,y2,y3,y4)]
  loss+=h/6*(rates[0][0]+2*rates[1][0]+2*rates[2][0]+rates[3][0])
  work+=h/6*(rates[0][1]+2*rates[1][1]+2*rates[2][1]+rates[3][1])
  u=cand;t=t0+j*h;last=j;maxCFL=max(maxCFL,cc);max_tail=max(max_tail,g.stats(u,NU)[4])
  del k1,k2,k3,k4,y2,y3,y4
  if j%stride==0 or j==target:
   d=diag(t,j,loss,work,'sample')
   for k in ('H_total','H_internal','E_dot'):
    if (prev[k]>0)!=(d[k]>0):crossings.append(dict(metric=k,t_left=prev['t'],t_right=t,left=prev[k],right=d[k]))
   rows.append(d)
   if j%snap==0:checkpoint(d)
   prev=d
   if j%(10*stride)==0 or j==target: print('FORCED_LEDGER',json.dumps(d),flush=True)
 if rows[-1]['step']!=last:rows.append(diag(t,last,loss,work,reason))
 d=rows[-1];checkpoint(d)
 with (out/'ledger.csv').open('w') as f0:
  wr=csv.DictWriter(f0,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
 summary=dict(n=g.n,dt=a.dt,nu=NU,gamma=a.gamma,target=a.T,anchor_time=t0,accepted=t,steps_accepted=last,
  reason=reason,initial=rows[0],final=d,crossings=crossings,rows=len(rows),max_tailD=max_tail,max_CFL=maxCFL,
  max_abs_energy_residual=max(abs(x['energy_residual']) for x in rows),max_transfer_defect=max(abs(x['transfer_defect']) for x in rows))
 atomic_json(out/'summary.json',summary);print('FORCED_TERMINAL',json.dumps(summary),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,required=True)
 p.add_argument('--gamma',type=float,required=True);p.add_argument('--T',type=float,default=6.);p.add_argument('--out',required=True);p.add_argument('--resume');run(p.parse_args())
