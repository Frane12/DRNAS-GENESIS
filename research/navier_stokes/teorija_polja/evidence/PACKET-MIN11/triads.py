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



def geometry(g,v,E0,seed):
 n=g.n;ax=g.ax;kvec=np.array(np.meshgrid(ax,ax,ax,indexing='ij'));k2=np.sum(kvec*kvec,axis=0);rad=np.sqrt(k2)
 keep=(np.max(abs(kvec),axis=0)<n/3)&(k2>0)
 def full(w):return fft.fftn(g.inv(w),axes=(-3,-2,-1),workers=2)/n**3
 U=full(v);U[:,~keep]=0;N=full(g.N(v));N[:,~keep]=0
 amp=np.sqrt(np.sum(abs(U)**2,axis=0));na=np.sqrt(np.sum(abs(N)**2,axis=0));E=float(np.sum(amp**2)/2)
 # Circular convolution is alias-free at retained modes because |p_i|,|q_i|,|k_i|<n/3.
 overlap=np.maximum(0,fft.ifftn(fft.fftn(amp,workers=2)**2,workers=2).real)
 pidx=np.argwhere(keep);pp=U[:,pidx[:,0],pidx[:,1],pidx[:,2]];pa=amp[pidx[:,0],pidx[:,1],pidx[:,2]]
 rng=np.random.default_rng(seed);result=[]
 for K in (2,4,8,12,16,24):
  m=(rad>=K)&(rad<2*K)&keep;z=np.arange(-2*K,2*K+1);r2=z[:,None,None]**2+z[None,:,None]**2+z[None,None,:]**2;full_lattice=float(np.sqrt(r2[(r2>=K*K)&(r2<4*K*K)].sum()))
  F=float(np.linalg.norm(na[m]));O=float(np.linalg.norm(rad[m]*overlap[m]))
  tail=float(np.sum(amp[rad>=K/2]**2)/2)
  cap=2*E0*full_lattice;tailcap=min(2*E,4*np.sqrt(E*tail))*full_lattice
  assert F<=O+1e-8*max(1,O),(F,O)
  assert O<=tailcap+1e-8*max(1,tailcap),(O,tailcap)
  assert F<=cap+1e-8*max(1,cap),(F,cap)
  X=float(np.linalg.norm(amp[m]));J=float(np.sum((U[:,m].conj()*N[:,m]).real))
  assert abs(J)<=X*F+1e-8*max(1,X*F)
  # Selected modes only: two largest nonlinear amplitudes, plus up to two seeded random modes.
  eligible=np.flatnonzero(m.ravel()&(na.ravel()>1e-10*max(1,F)))
  ordered=eligible[np.argsort(na.ravel()[eligible])[-2:]]
  remaining=np.setdiff1d(eligible,ordered);chosen=np.concatenate([ordered,rng.choice(remaining,size=min(2,len(remaining)),replace=False)])
  modes=[]
  for j,flat in enumerate(chosen):
   ix=np.array(np.unravel_index(flat,(n,n,n)));ki=kvec[:,ix[0],ix[1],ix[2]];kn=float(np.linalg.norm(ki));qidx=(ix[None,:]-pidx)%n
   qq=U[:,qidx[:,0],qidx[:,1],qidx[:,2]];qa=amp[qidx[:,0],qidx[:,1],qidx[:,2]]
   kd=np.sum(ki[:,None]*pp,axis=0);proj=qq-ki[:,None]*np.sum(ki[:,None]*qq,axis=0)/kn**2
   pairs=kd[None,:]*proj;direct=-1j*np.sum(pairs,axis=1)
   A=float(np.sum(pa*qa));B=float(np.sum(np.linalg.norm(pairs,axis=0))/kn)
   actual=N[:,ix[0],ix[1],ix[2]];err=float(np.linalg.norm(direct-actual))
   assert err<2e-8*max(1,kn*A), (ki,err,kn*A)
   assert abs(A-overlap[tuple(ix)])<2e-8*max(1,A)
   assert B<=A+2e-8*max(1,A) and np.linalg.norm(actual)<=kn*B+2e-8*max(1,kn*B)
   a_factor=A/(2*E0);g_factor=B/A if A>0 else 0.;phase=float(np.linalg.norm(actual))/(kn*B) if B>0 else 0.
   modes.append(dict(k=ki.tolist(),selection='top' if j<len(ordered) else 'seeded',availability=a_factor,geometry=g_factor,phase_coherence=phase,eta_mode=float(np.linalg.norm(actual))/(2*E0*kn),identity_error=err))
  result.append(dict(K=K,complete_shell=bool(2*K<=n/3),F=F,cap=cap,eta=F/cap,overlap=O,overlap_eta=O/cap,geometry_and_phase=F/O if O>1e-25 else None,tail_energy=tail,tail_cap=tailcap,tail_cap_eta=tailcap/cap,J=J,work_alignment=J/(X*F) if X*F>1e-25 else None,modes=modes))
 return result

def run(a):
 g0=Grid(24);x=np.arange(g0.n)*2*np.pi/g0.n;X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
 if a.kind=='optimized':
  opts=[optimize(g0,s,144,.0005,35) for s in range(4)]
  v0,info=max(opts,key=lambda x:x[1]['optimized']);print('OPTIMIZATION',info,flush=True)
 elif a.kind=='heat':v0=g0.proj(g0.F(np.array([np.sin(Y)+np.sin(6*Y)/36,0*X,0*X])))
 else:
  r=np.sqrt(g0.k2);v0=g0.norm(g0.proj(g0.F(np.random.default_rng(a.seed).standard_normal((3,g0.n,g0.n,g0.n))))*((r<=6)&(r>0))*np.exp(-((r-3.5)/1.8)**2),144)
 g=Grid(a.n);v=g.proj(pad(v0,g0,g));nu=a.nu;t=0.;steps=0;rows=[];E0=g.ip(v,v)/2
 a.out.mkdir(parents=True,exist_ok=True)
 def diag():
  row=dict(t=t,E=g.ip(v,v)/2,G=g.G(v),bands=geometry(g,v,E0,a.seed))
  if a.kind=='heat':assert max(b['F'] for b in row['bands'])<1e-9
  rows.append(row);print(json.dumps(row),flush=True);(a.out/'trace.json').write_text(json.dumps(rows,indent=2))
 diag()
 while t<a.T-1e-12:
  speed=float(np.max(np.sqrt(np.sum(g.inv(v)**2,axis=0))))
  target=min(a.T,(int((t+1e-10)/a.sample)+1)*a.sample)
  dt=min(a.dt,target-t,.25*(2*np.pi/a.n)/max(speed,1e-15),.3/max(nu*float(g.k2[g.mask].max()),1e-15))
  if dt<1e-10:raise RuntimeError('step budget exhausted')
  f1=g.rhs(v,nu);f2=g.rhs(v+dt*f1/2,nu);f3=g.rhs(v+dt*f2/2,nu);f4=g.rhs(v+dt*f3,nu)
  v=g.proj(v+dt*(f1+2*f2+2*f3+f4)/6);t+=dt;steps+=1
  assert np.isfinite(v).all()
  if abs(t-target)<1e-10:diag()
  if steps>200000:raise RuntimeError('step budget exhausted')
 np.savez_compressed(a.out/'checkpoint.npz',v=v,n=a.n,t=t,nu=nu)
 print(json.dumps(dict(status='COMPLETED',n=a.n,kind=a.kind,t=t,steps=steps,nu=nu)),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True);p.add_argument('--dt',type=float,default=.0025);p.add_argument('--sample',type=float,default=.02);p.add_argument('--kind',choices=['optimized','random','heat'],required=True);p.add_argument('--seed',type=int,default=173);p.add_argument('--out',type=Path,required=True);run(p.parse_args())
