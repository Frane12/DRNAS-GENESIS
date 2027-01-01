"""Matched full 3DNS Fourier RK4 stress test, no forcing or clipping."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy import fft
import json,sys,time
from pathlib import Path
from itertools import product
class Grid:
 def __init__(self,N,K):
  self.N=N;self.K=K
  a=np.fft.fftfreq(N)*N
  self.k=np.array(np.meshgrid(a,a,a,indexing='ij'))
  self.k2=np.sum(self.k**2,axis=0);self.inv=np.divide(1,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)
  self.mask=np.max(abs(self.k),axis=0)<=K
  self.edge=np.max(abs(self.k),axis=0)>=K-1
 def hat(self,u):return fft.fftn(u,axes=(-3,-2,-1),norm='forward')
 def real(self,u):return fft.ifftn(u,axes=(-3,-2,-1),norm='forward').real
 def project(self,u):return (u-self.k*np.sum(self.k*u,axis=0)*self.inv)*self.mask
 def curl(self,u):return 1j*np.cross(self.k,u,axisa=0,axisb=0,axisc=0)
 def adv(self,u,v):
  f=np.zeros_like(v)
  for j in range(3): f+=u[j]*self.real(1j*self.k[j]*v)
  return self.hat(f)
 def rhs(self,v,form,nu):
  u=self.real(v)
  if form=='adv':f=-self.adv(u,v)
  elif form=='rot':f=self.hat(np.cross(u,self.real(self.curl(v)),axisa=0,axisb=0,axisc=0))
  else:raise ValueError(form)
  return self.project(f)-nu*self.k2*v
 def metrics(self,v):
  E=.5*np.sum(abs(v)**2);Z=.5*np.sum(self.k2*abs(v)**2);w=self.real(self.curl(v))
  G=np.einsum('ixyz,jxyz->ij',w,w)/self.N**3/2
  A=np.stack([self.real(1j*self.k[j]*v) for j in range(3)],axis=1)
  S=(A+A.swapaxes(0,1))/2
  P=np.mean(np.sum(w*np.einsum('ijxyz,jxyz->ixyz',S,w),axis=0))
  return dict(E=float(E),Z=float(Z),tail=float(.5*np.sum(self.edge*self.k2*abs(v)**2)/Z),omega_max=float(np.max(np.linalg.norm(w,axis=0))),G=G.tolist(),P=float(P),div=float(np.linalg.norm(np.sum(self.k*v,axis=0))),D=float(np.sum(self.k2**2*abs(v)**2)))
def initial(g,eps,m=6,seed=17):
 v=np.zeros((3,g.N,g.N,g.N),complex)
 for k,e in [((m,m,0),(0,0,1)),((m,0,m),(0,1,0)),((0,m,m),(1,0,0))]:
  k=np.array(k);e=np.array(e);f=-np.cross(k,e)/np.linalg.norm(k)
  a=(e-1j*f)/(2*np.sqrt(3));v[(slice(None),*tuple(k%g.N))]=a;v[(slice(None),*tuple(-k%g.N))]=a.conj()
 # same deterministic, solenoidal six-mode three-dimensional perturbation on all grids
 rng=np.random.default_rng(seed)
 for k in [(1,2,3),(3,-2,1),(2,1,-3),(5,4,-3),(4,-5,2),(3,5,4)]:
  k=np.array(k);a=rng.normal(size=3)+1j*rng.normal(size=3);a-=k*np.dot(k,a)/np.dot(k,k);a/=np.linalg.norm(a);a*=eps/np.sqrt(12)
  v[(slice(None),*tuple(k%g.N))]+=a;v[(slice(None),*tuple(-k%g.N))]+=a.conj()
 return v/np.linalg.norm(v)
def run(N,K,form,eps,dt,end,nu,out):
 g=Grid(N,K)
 if eps<0:
  path=Path(__file__).resolve().parent.parent/'worst_three_axis/ic/opt09.npz'
  if not path.exists():path=Path(os.environ.get('DRNAS_REPO',Path(__file__).resolve().parent.parent/'drnas_replay'))/'research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/worst_three_axis/ic/opt09.npz'
  z=np.load(path);v=np.zeros((3,N,N,N),complex)
  for k,a in zip(z['modes'].T,z['a'].T):
   if np.any(a): 
    assert max(abs(k))<=K
    v[(slice(None),*tuple(k%N))]=a
    if k[2]>0:v[(slice(None),*tuple(-k%N))]=a.conj()
  # Native input contains conjugate pairs? Check imaginary leakage and restore Hermitian if necessary.
  assert np.max(abs(g.hat(g.real(v))-v))<1e-12
  v=g.project(v)
 else:v=initial(g,eps)
 v0=v.copy();rows=[];states=[];t=0.;step=0;diss=0.;inj=0.;bkm=0.;status='FINISHED';clock=time.monotonic()
 E0=.5;Z0=.5*np.sum(g.k2*abs(v)**2)
 def rate(v):
  f=g.rhs(v,form,nu);dis=nu*np.sum(g.k2*abs(v)**2)
  return f,dis,float(np.real(np.vdot(v,f)))+dis
 def save():
  data=g.metrics(v);data.update(t=t,step=step,energy_defect=float(data['E']-E0+diss),dis=float(diss),nonphysical_work=float(inj),bkm=float(bkm),beltrami_baseline_distance=float(np.linalg.norm(v-v0*np.exp(-nu*72*t))))
  rows.append(data);states.append(v.copy());return data
 prev=save();nextsave=.05
 while t<end-1e-12:
  h=min(dt,end-t);a,d1,j1=rate(v);b,d2,j2=rate(v+h*a/2);c,d3,j3=rate(v+h*b/2);d,d4,j4=rate(v+h*c)
  v+=h*(a+2*b+2*c+d)/6;t+=h;step+=1;diss+=h*(d1+2*d2+2*d3+d4)/6;inj+=h*(j1+2*j2+2*j3+j4)/6
  E=.5*np.sum(abs(v)**2);Z=.5*np.sum(g.k2*abs(v)**2)
  if not np.isfinite(E) or E>10*E0 or Z>50*Z0:
   status='NUMERICAL_RUNAWAY';cur=save();bkm+=.5*(cur['omega_max']+prev['omega_max'])*(t-prev['t']);cur['bkm']=float(bkm);break
  if t+1e-10>=nextsave or t>=end-1e-12:
   cur=save();bkm+=.5*(cur['omega_max']+prev['omega_max'])*(t-prev['t']);cur['bkm']=float(bkm);prev=cur;nextsave+=.05
 p=Path(out);np.savez_compressed(p.with_suffix('.npz'),v=v,states=np.array(states));p.write_text(json.dumps(dict(N=N,K=K,form=form,eps=eps,dt=dt,nu=nu,end=end,status=status,rows=rows),indent=1))
 print(p.name,status,'t',round(t,5),'E/E0',round(rows[-1]['E']/E0,7),'Z/Z0',round(rows[-1]['Z']/Z0,7),'tail',round(rows[-1]['tail'],5),'secs',round(time.monotonic()-clock,1),flush=True)
if __name__=='__main__':
 N,K,form,eps,dt,end,nu,out=sys.argv[1:];run(int(N),int(K),form,float(eps),float(dt),float(end),float(nu),out)
