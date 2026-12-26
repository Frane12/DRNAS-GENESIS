"""Same physical packet; adaptive timestep and streaming anchor diagnostics."""
import argparse,csv,json,math,resource,time
from pathlib import Path
import numpy as np
from scipy import fft
from lifecycle import packet,base,diagnostics
from fourier import Grid,dot
def split_rhs(g,h,return_speed=False):
 u=g.inv(h);w=g.inv(g.curl(h))
 l=g.f(np.cross(u,w,axisa=0,axisb=0,axisc=0))
 f=(g.project(l)-g.nu*g.k2*h)*g.mask
 if return_speed:return f,float(np.max(np.sum(abs(u),axis=0)))
 return f
def initial(g,h):
 lo=Grid(20,g.nu);a=packet(lo,1)/20**3
 b=h/g.n**3
 k=lo.K
 diff=max(float(np.max(abs(a[:,i%20,j%20,l]-b[:,i%g.n,j%g.n,l]))) for i in range(-k,k+1) for j in range(-k,k+1) for l in range(k+1))
 assert diff<1e-14
 return diff
def save(p,**x):
 tmp=p.with_name(p.name+'.tmp')
 with tmp.open('wb') as f:np.savez(f,**x)
 tmp.replace(p)
def atomic_json(path, obj):
 tmp=path.with_name(path.name+'.tmp')
 tmp.write_text(json.dumps(obj,indent=2)+'\n')
 tmp.replace(path)
def run(a):
 o=Path(a.out);o.mkdir()
 g=Grid(a.n,.00265);h=packet(g,1);t=0.;E,Z,P,Dpv=base(g,h); M=Z;T=a.T
 if a.m!=1:
  h=packet(g,a.m);E,Z,P,Dpv=base(g,h); M=Z
 initerr=initial(g,h) if a.m==1 else None
 start=time.monotonic()
 resume_step=0
 if a.resume_state:
  with np.load(a.resume_state,allow_pickle=False) as ck:
   assert int(ck['n'])==a.n and int(ck['m'])==a.m and float(ck['nu'])==g.nu
   assert float(ck['factor'])==a.factor and float(ck['max_dt'])==a.max_dt
   h=ck['h']; t=float(ck['t']); M=float(ck['M']); resume_step=int(ck['step'])
   assert h.shape==(3,g.n,g.n,g.n//2+1) and t<T
 first_t=t
 phase=dict(n=a.n,K=g.K,nu=g.nu,m=a.m,E0=E,Z0=Z,P0=P,D0=g.nu*Dpv,max_dt=a.max_dt,dt_factor=a.factor,
  reference_initial_max_abs=initerr,termination='in_progress',configured_T=T,initial_native_checkpoint=a.resume_state,initial_t=first_t,
  criteria='resolved requires tail_D <= 0.05 and tail_Z <= 0.01; confirm H<=0 on ≥3 samples spanning ≥0.32 iff eligible, no finer agreement inferred')
 atomic_json(o/'run.json',phase)
 c=0.36;delta0=None; count=resume_step; vmax=0.;dt_lo=float('inf');dt_hi=0.
 ach=0; t_first=None; t_last=None
 # dense scalar curve only; expensive signed stocks at explicit checkpoints.
 sparse={0.,.48,.8,1.12,1.6,2.4,2.88,3.2,3.68,4.0}
 cadence=.16
 samples=[round(i*cadence,12) for i in range(math.floor(T/cadence+1e-10)+1)]
 if samples[-1]<T-1e-12:samples.append(T)
 samples=[first_t]+[x for x in samples if x>first_t+2e-14]
 f0=(o/'global.csv').open('x')
 f1=(o/'signed.csv').open('x')
 f2=(o/'steps.csv').open('x'); steps=csv.writer(f2);steps.writerow(['step','t','dt','advective_limit','diffusive_limit','vmax_L1'])
 ws=None
 for j_target,target in enumerate(samples):
  while t<target-2e-14:
   k1,vel=split_rhs(g,h,True); adv=c/(max(vel,1e-12)*g.K)
   diff=.5/(g.nu*3*g.K*g.K)
   dt=min(target-t,a.factor*min(a.max_dt,adv,diff))
   k2=split_rhs(g,h+dt/2*k1);k3=split_rhs(g,h+dt/2*k2);k4=split_rhs(g,h+dt*k3)
   h+=dt/6*(k1+2*k2+2*k3+k4);t+=dt;count+=1
   mult=np.where((g.k[2]==0)|(g.k[2]==g.n/2),1,2)
   M=max(M,.5*float(np.sum(g.k2*np.sum(abs(h)**2,axis=0)*mult))/g.n**6)
   dt_lo=min(dt_lo,dt);dt_hi=max(dt_hi,dt);vmax=max(vmax,vel)
   steps.writerow([count,t,dt,adv,diff,vel])
   if count%a.checkpoint_every==0:
    save(o/'latest-step.npz',h=h,nu=g.nu,M=M,t=t,n=a.n,m=a.m,step=count,factor=a.factor,max_dt=a.max_dt)
    f2.flush()
  t=target
  E,Z,P,Dpv=base(g,h);D=g.nu*Dpv;H=P-D
  mult=np.where((g.k[2]==0)|(g.k[2]==g.n/2),1,2);energy=np.sum(abs(h)**2,axis=0)*mult
  z=g.k2*energy;p=g.k2*z;hi=g.k2>(.8*g.K)**2;tail_D=float(p[hi].sum()/p.sum());tail_Z=float(z[hi].sum()/z.sum())
  eligible=(tail_D<=.05 and tail_Z<=.01)
  if H<=0 and eligible:
   if ach==0:t_first=t
   ach+=1;t_last=t
  else:ach=0;t_first=None;t_last=None
  r=dict(t=t,E=E,Z=Z,M=M,P=P,D=D,H=H,R=P/D,tail_D=tail_D,tail_Z=tail_Z,eligible=eligible,step=count,elapsed=time.monotonic()-start)
  if j_target==0:w=csv.DictWriter(f0,fieldnames=r);w.writeheader()
  w.writerow(r);f0.flush();f2.flush()
  updown=delta0 is not None and (delta0>0)!=(H>0)
  if j_target==0 or t in sparse or updown or t==T:
   save(o/'latest-anchor.npz',h=h,nu=g.nu,M=M,t=t,n=a.n,m=a.m)
   d=diagnostics(g,h,M,None,t)
   if ws is None:ws=csv.DictWriter(f1,fieldnames=d);ws.writeheader()
   ws.writerow(d);f1.flush()
  delta0=H
  phase.update(last=r,max_dt_used=dt_hi,min_dt=dt_lo if count else None,nsteps=count,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,termination='in_progress')
  atomic_json(o/'run.json',phase)
  if a.stop_on_sustained and ach>=3 and t_last-t_first>=.32-1e-10:
   phase['termination']='eligible_sampled_downcross_and_sustained';break
 else:phase['termination']='horizon'
 atomic_json(o/'run.json',phase)
 for f in (f0,f1,f2):f.close()
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=96);p.add_argument('--m',type=int,default=1)
 p.add_argument('--T',type=float,default=3.2);p.add_argument('--max-dt',type=float,default=.004);p.add_argument('--factor',type=float,default=1)
 p.add_argument('--checkpoint-every',type=int,default=20);p.add_argument('--resume-state');p.add_argument('--workers',type=int,default=4);p.add_argument('--stop-on-sustained',action='store_true');p.add_argument('--out',required=True)
 a=p.parse_args()
 with fft.set_workers(a.workers):run(a)
