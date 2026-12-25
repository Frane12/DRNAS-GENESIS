"""Event-time prediction pilot, one original seed per lane, no resets.
Exact semidiscrete tangent for log viscosity and material positions.
Full unmasked and native Galerkin instantaneous event functions distinguished.
Directional derivatives evaluated by centered perturbations of (u,x,nu)
along the independently integrated tangent, not from perturbed trajectories.
"""
import argparse,json,math,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
import nemesis_pressure_history_continuation as m

def rhs(g,u,x,w,z,nu,tangent):
 ur=g.inv(u); om=g.inv(g.curl(u))
 N=g.project(g.fwd(m.cross(ur,om)))
 du=g.mask*(N-nu*g.k2*u); dx=g.vel(u,x)
 if not tangent:return du,dx,w,z
 wr=g.inv(w); omw=g.inv(g.curl(w))
 dw=g.mask*(g.project(g.fwd(m.cross(wr,om)+m.cross(ur,omw)))-nu*g.k2*(w+u))
 dz=[]
 for j,p in enumerate(x):
  phase=g.phase(p); G=np.column_stack([g.at(u,phase,(k,)) for k in range(3)])
  dz.append(g.at(w,phase)+G@z[j])
 return du,dx,dw,np.array(dz)

def shift(y,k,h):return tuple(v+h*d for v,d in zip(y,k))
def step(g,y,dt,nu,tangent):
 u=y[0]
 if dt*g.cut*float(np.sum(np.sqrt(np.sum(abs(u)**2,axis=0))))>.22:raise ValueError('CFL')
 k1=rhs(g,*y,nu,tangent); y2=shift(y,k1,dt/2)
 k2=rhs(g,*y2,nu,tangent); y3=shift(y,k2,dt/2)
 k3=rhs(g,*y3,nu,tangent); y4=shift(y,k3,dt)
 k4=rhs(g,*y4,nu,tangent)
 yn=tuple(v+dt*(a+2*b+2*c+d)/6 for v,a,b,c,d in zip(y,k1,k2,k3,k4))
 tail=max(g.tail(v[0]) for v in (y2,y3,y4,yn))
 if tail>=m.GATE or not all(np.isfinite(v).all() for v in yn):raise ValueError('spectral capacity or nonfinite')
 return yn,tail

def event(g,y,t,nu):
 m.NU=nu
 row=m.diag(g,y[0],y[1],t,0.,0.,0.,False)
 return {k:float(row[k]) for k in ('grad_rate','grad_rate_native','crit_rate','crit_rate_native','H','Gamma','Scrit','b','tail')}

def root(g,left,right,tl,tr,fl,fr,key,nu,tangent):
 # Left endpoint state is continuously integrated from initial condition.
 # Substep localization over one accepted sampling interval. Bisection is
 # solely interpolation within the original time step, not a physical reset.
 y=left;t=tl;lo=tl;hi=tr
 for _ in range(23):
  mid=(lo+hi)/2
  # Integrate the original left state to mid in steps <= original dt.
  h=(mid-tl)/math.ceil((mid-tl)/DT-1e-10)
  ym=left
  for i in range(math.ceil((mid-tl)/DT-1e-10)):ym,_=step(g,ym,h,nu,tangent)
  fm=event(g,ym,mid,nu)[key]
  if fm*fl[key]>0:lo=mid
  else:hi=mid
  y=ym;t=mid
 # Independent symmetric directional perturbations of full diagnostic.
 # State derivatives in y[2:4] are integrated tangent, and explicit nu dependence retained.
 slope=[]
 for eta in (1e-4,5e-5):
  deriv=rhs(g,*y,nu,tangent)
  yp=shift(y,deriv,eta);ym=shift(y,deriv,-eta)
  ft=(event(g,yp,t+eta,nu)[key]-event(g,ym,t-eta,nu)[key])/(2*eta)
  if tangent:
   dplus=(y[0]+eta*y[2],y[1]+eta*y[3],y[2],y[3])
   dminus=(y[0]-eta*y[2],y[1]-eta*y[3],y[2],y[3])
   fp=(event(g,dplus,t,nu*math.exp(eta))[key]-event(g,dminus,t,nu*math.exp(-eta))[key])/(2*eta)
   slope.append(dict(eta=eta,ft=ft,flambda=fp,dTdlognu=-fp/ft,amplitude_scaling=-t+fp/ft))
  else:slope.append(dict(eta=eta,ft=ft))
 return dict(key=key,T=t,bracket=[lo,hi],event=event(g,y,t,nu)[key],derivatives=slope)

def run(a):
 global DT
 DT=a.dt
 g=m.Grid(a.n,a.workers);u=m.initial(g);nu=m.NU*math.exp(a.lognu);x=m.XINIT.copy()
 y=(u,x,np.zeros_like(u),np.zeros_like(x));t=0.;maxtail=0.;events=[];rows=[]
 keys=('grad_rate','grad_rate_native','crit_rate','crit_rate_native')
 seen=set();reason='target'
 obs=.002
 prev=event(g,y,t,nu);rows.append(dict(t=t,**prev))
 lasty=y;lastt=0.
 if a.smoke:
  # Exact tangent RHS derivative checked independent centered finite differences.
  rng=np.random.default_rng(42);w=g.mask*g.project(g.fwd(rng.normal(size=(3,g.n,g.n,g.n))))*.01
  z=rng.normal(size=(2,3))*.01;yy=(u,x,w,z)
  der=rhs(g,*yy,nu,True)
  ep=1e-5
  plus=rhs(g,u+ep*w,x+ep*z,w,z,nu*math.exp(ep),False)
  minus=rhs(g,u-ep*w,x-ep*z,w,z,nu*math.exp(-ep),False)
  assert max(np.max(abs((plus[i]-minus[i])/(2*ep)-der[i+2])) for i in range(2))<1e-7
  assert abs(prev['grad_rate']-m.EXPECTED['grad_rate'])<1e-9
  print('SMOKE PASS',flush=True)
 while t<a.T-1e-12:
  goal=min(a.T,(round(t/obs)+1)*obs)
  try:
   while t<goal-1e-12:
    h=min(DT,goal-t);yn,ta=step(g,y,h,nu,a.tangent)
    maxtail=max(maxtail,ta);y=yn;t+=h
   t=goal
  except ValueError as ex:reason=str(ex);break
  cur=event(g,y,t,nu);row=dict(t=t,**cur);rows.append(row)
  if round(t/obs)%10==0:print('TRACE',json.dumps(row),flush=True)
  for key in keys:
   if key not in seen and cur[key]*prev[key]<0:
    ev=root(g,lasty,y,lastt,t,prev,cur,key,nu,a.tangent);events.append(ev);seen.add(key);print('EVENT',json.dumps(ev),flush=True)
  lasty=y;lastt=t;prev=cur
 out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
 summary=dict(n=a.n,dt=DT,nu=nu,lognu=a.lognu,tangent=a.tangent,reason=reason,accepted=t,max_tail=maxtail,events=events,rows=rows,field_sha=hashlib.sha256(y[0].tobytes()).hexdigest())
 (out/'summary.json').write_text(json.dumps(summary,indent=2));np.savez_compressed(out/'last.npz',u=y[0],x=y[1],w=y[2],z=y[3],t=t,nu=nu)
 print('DONE',json.dumps({k:v for k,v in summary.items() if k!='rows'}),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,default=.39);p.add_argument('--lognu',type=float,default=0);p.add_argument('--tangent',action='store_true');p.add_argument('--smoke',action='store_true');p.add_argument('--workers',type=int,default=2);p.add_argument('--out',required=True);run(p.parse_args())
