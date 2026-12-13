"""Unforced 3D periodic NS adversarial stress. A finite Galerkin experiment, not a continuum proof."""
import argparse,json,time
from pathlib import Path
import numpy as np
import scipy.fft as fft

def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
class Grid:
 def __init__(self,n,cut=True):
  self.n=n;self.ax=np.rint(fft.fftfreq(n)*n).astype(int);self.az=np.arange(n//2+1);self.k=np.array(np.meshgrid(self.ax,self.ax,self.az,indexing='ij'),float);self.k2=np.sum(self.k**2,axis=0);self.inv2=np.divide(1.,self.k2,out=np.zeros_like(self.k2),where=self.k2>0);self.mask=(np.max(abs(self.k),axis=0)<n/3) if cut else np.ones(self.k2.shape,bool);self.mask[0,0,0]=False;self.w=np.ones(n//2+1);self.w[1:-1]=2
 def F(self,x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)/self.n**3
 def inv(self,x):return fft.irfftn(x,s=(self.n,)*3,axes=(-3,-2,-1),workers=2)*self.n**3
 def proj(self,v):return (v-self.k*np.sum(self.k*v,axis=0)*self.inv2)*self.mask
 def ip(self,a,b):return float(np.sum((a.conj()*b).real*self.w))
 def curl(self,v):return 1j*cross(self.k,v)
 def N(self,v):return self.proj(self.F(cross(self.inv(v),self.inv(self.curl(v)))))
 def rhs(self,v,nu):return self.N(v)-nu*self.k2*v
 def G(self,v):return self.ip(v,self.k2*v)
 def norm(self,v,G):return v*np.sqrt(G/self.G(v))
 def grad(self,v,N=None):
  if N is None:N=self.N(v)
  y=self.inv(self.k2*v);return self.proj(self.k2*N+self.F(cross(self.inv(self.curl(v)),y))+self.curl(self.F(cross(y,self.inv(v)))))
def pad(v,g,h):
 out=np.zeros((3,h.n,h.n,h.n//2+1),complex);ix=g.ax%h.n;iz=g.az;out[:,ix[:,None,None],ix[None,:,None],iz[None,None,:]]=v;return out
def optimize(g,seed,G,nu,steps):
 rng=np.random.default_rng(seed);r=np.sqrt(g.k2);support=(r<=6)&(r>0)
 v=g.norm(g.proj(g.F(rng.standard_normal((3,g.n,g.n,g.n))))*support*np.exp(-((r-3.5)/1.8)**2),G)
 def obj(v):return g.ip(g.k2*v,g.N(v))-nu*g.ip(g.k2*v,g.k2*v)
 first=old=obj(v);raw=g.proj(g.F(rng.standard_normal((3,g.n,g.n,g.n))))*support;d=raw-v*g.ip(g.k2*v,raw)/G;grad=g.grad(v)-2*nu*g.k2**2*v;eps=1e-5;fd=(obj(g.norm(v+eps*d,G))-obj(g.norm(v-eps*d,G)))/(2*eps);gd=g.ip(grad,d)
 for i in range(steps):
  d=(g.grad(v)-2*nu*g.k2**2*v)*support*g.inv2;d-=v*g.ip(g.k2*v,d)/G;dg=g.G(d)
  if dg<1e-20:break
  d*=np.sqrt(G/dg);alpha=.12
  for _ in range(10):
   c=g.norm(v+alpha*d,G);value=obj(c)
   if value>old+1e-10:break
   alpha*=.5
  else:break
  v,old=c,value
 return v,dict(seed=seed,initial=first,optimized=old,iterations=i+1,gradient_rel_error=abs(fd-gd)/max(1,abs(fd),abs(gd)))


def run(a):
 g0=Grid(24);x=np.arange(g0.n)*2*np.pi/g0.n;X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
 if a.kind=='optimized':
  opts=[optimize(g0,s,144,.0005,35) for s in range(4)]
  v0,info=max(opts,key=lambda x:x[1]['optimized']);print('OPTIMIZATION',info,flush=True)
 elif a.kind=='heat':
  v0=g0.proj(g0.F(np.array([np.sin(Y)+np.sin(6*Y)/36,0*X,0*X])))
 else:
  r=np.sqrt(g0.k2);v0=g0.norm(g0.proj(g0.F(np.random.default_rng(a.seed).standard_normal((3,g0.n,g0.n,g0.n))))*((r<=6)&(r>0))*np.exp(-((r-3.5)/1.8)**2),144)
 g=Grid(a.n);v=g.proj(pad(v0,g0,g));nu=a.nu;t=0.;steps=0;rows=[]
 a.out.mkdir(parents=True,exist_ok=True)
 cuts=np.array([2,4,8,12,16,24]);masks=[(g.k2>=K*K)&(g.k2<(2*K)**2)&g.mask for K in cuts]
 # Full lattice shell constant, independent of resolution. Fourier averages on [0,2pi]^3.
 lattice=[]
 for K in cuts:
  z=np.arange(-2*K,2*K+1);q=z[:,None,None]**2+z[None,:,None]**2+z[None,None,:]**2
  sel=(q>=K*K)&(q<(2*K)**2)
  lattice.append(float(np.sqrt(q[sel].sum())))
 lattice=np.array(lattice);alpha=nu*cuts**2;E0=g.ip(v,v)/2;Fcap=2*E0*lattice
 def panel(v,f):
  N=f+nu*g.k2*v;power=np.sum(abs(v)**2,axis=0)*g.w;work=np.sum((v.conj()*N).real,axis=0)*g.w;forcing=np.sum(abs(N)**2,axis=0)*g.w
  E=[];G=[];P=[];J=[];F=[]
  for m in masks:
   p=power[m];q=g.k2[m];E.append(.5*p.sum());G.append((q*p).sum());P.append((q*q*p).sum());J.append(work[m].sum());F.append(np.sqrt(forcing[m].sum()))
  return tuple(np.array(z) for z in (E,G,P,J,F))
 initial=panel(v,g.rhs(v,nu));x0=np.sqrt(2*initial[0]);conv=x0.copy();forceint=np.zeros(len(cuts));positive=np.zeros(len(cuts));negative=np.zeros(len(cuts));loss=np.zeros(len(cuts));peakF=np.zeros(len(cuts))
 def diag():
  E,G,P,J,F=panel(v,g.rhs(v,nu));amplitude=np.sqrt(2*E)
  assert np.all(G>=2*cuts**2*E-1e-10*np.maximum(1,G))
  assert np.all(G<=8*cuts**2*E+1e-10*np.maximum(1,G))
  assert np.all(F<=Fcap+1e-10*np.maximum(1,Fcap)),(F,Fcap)
  assert np.all(abs(J)<=amplitude*F+1e-10*np.maximum(1,abs(J)))
  # Uniform analytical bound for a true solution, stage-integrated measured forcing envelope is diagnostic.
  analytic=x0*np.exp(-alpha*t)+Fcap*(-np.expm1(-alpha*t))/alpha
  lower_time=np.maximum(0,amplitude-x0)/Fcap
  row=dict(t=t,E=g.ip(v,v)/2,G=g.G(v),bands=[])
  for i,K in enumerate(cuts):
   row['bands'].append(dict(K=int(K),complete_shell=bool(2*K<=a.n/3),E=float(E[i]),G=float(G[i]),P=float(P[i]),amplitude=float(amplitude[i]),J=float(J[i]),F=float(F[i]),Fcap=float(Fcap[i]),peak_F=float(peakF[i]),analytic_amplitude_envelope=float(analytic[i]),measured_amplitude_envelope=float(conv[i]),analytic_margin=float(analytic[i]-amplitude[i]),measured_margin=float(conv[i]-amplitude[i]),minimum_time_lower=float(lower_time[i]),minimum_energy_for_G=float(G[i]/(8*K*K)),positive_net_band_energy=float(positive[i]),negative_net_band_energy=float(negative[i]),viscous_energy_loss=float(loss[i]),energy_ledger_defect=float(E[i]-initial[0][i]-positive[i]+negative[i]+loss[i]),integrated_force=float(forceint[i])))
  if a.kind=='heat':
   # shell [4,8) contains only k=6; exact diffusion and vanishing nonlinear work.
   i=1;expected=np.exp(-2*nu*36*t)/(4*6**4)
   assert abs(E[i]-expected)<1e-10 and F[i]<1e-9,(E[i],expected,F[i])
  rows.append(row);print(json.dumps(row),flush=True);(a.out/'trace.json').write_text(json.dumps(rows,indent=2))
 diag()
 while t<a.T-1e-12:
  speed=float(np.max(np.sqrt(np.sum(g.inv(v)**2,axis=0))))
  target=min(a.T,(int((t+1e-10)/a.sample)+1)*a.sample)
  dt=min(a.dt,target-t,.25*(2*np.pi/a.n)/max(speed,1e-15),.3/max(nu*float(g.k2[g.mask].max()),1e-15))
  if dt<1e-10:raise RuntimeError('step budget exhausted')
  v1=v;f1=g.rhs(v1,nu);v2=v+dt*f1/2;f2=g.rhs(v2,nu);v3=v+dt*f2/2;f3=g.rhs(v3,nu);v4=v+dt*f3;f4=g.rhs(v4,nu)
  conv*=np.exp(-alpha*dt)
  for weight,stage,state,f in zip((1,2,2,1),(0,.5,.5,1),(v1,v2,v3,v4),(f1,f2,f3,f4)):
   E,G,P,J,F=panel(state,f);h=dt*weight/6
   conv+=h*np.exp(-alpha*dt*(1-stage))*F;forceint+=h*F;positive+=h*np.maximum(J,0);negative+=h*np.maximum(-J,0);loss+=h*nu*G;peakF=np.maximum(peakF,F)
  v=g.proj(v+dt*(f1+2*f2+2*f3+f4)/6);t+=dt;steps+=1
  assert np.isfinite(v).all()
  if abs(t-target)<1e-10:diag()
  if steps>200000:raise RuntimeError('step budget exhausted')
 np.savez_compressed(a.out/'checkpoint.npz',v=v,n=a.n,t=t,nu=nu)
 print(json.dumps(dict(status='COMPLETED',n=a.n,kind=a.kind,t=t,steps=steps,nu=nu)),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True);p.add_argument('--dt',type=float,default=.0025);p.add_argument('--sample',type=float,default=.01);p.add_argument('--kind',choices=['optimized','random','heat'],required=True);p.add_argument('--seed',type=int,default=173);p.add_argument('--out',type=Path,required=True);run(p.parse_args())
