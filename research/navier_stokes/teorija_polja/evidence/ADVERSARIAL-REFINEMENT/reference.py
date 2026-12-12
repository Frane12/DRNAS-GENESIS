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
def tangent(g,v,nu):
 # M=3N/2: its Nyquist exceeds twice the original strict N/3 cutoff.
 h=Grid(3*g.n//2,False);w=pad(v,g,h);N=h.N(w);grad=h.grad(w,N);mask=np.max(abs(h.k),axis=0)<g.n/3;R=N*(~mask);full=h.ip(grad,N-nu*h.k2*w);removed=h.ip(grad,R)
 return dict(I=h.ip(h.k2*w,N),I_dot_full=full,I_dot_galerkin=full-removed,discarded_I_dot=removed,nonlinear_residual_relative=np.sqrt(h.ip(R,R)/max(h.ip(N,N),1e-300)))
def run(n,dt,T,nu,base,source,label,out):
 g=Grid(n);v=g.proj(pad(base,source,g));rows=[];start=time.time();t=0.
 def diag():
  av=g.k2*v;E=g.ip(v,v)/2;G=g.G(v);P=g.ip(av,av);N=g.N(v);I=g.ip(av,N);e=np.sum(abs(v)**2,axis=0)*g.w;gm=g.k2*e;speed=np.max(np.sqrt(np.sum(g.inv(v)**2,axis=0)));om=np.max(np.sqrt(np.sum(g.inv(g.curl(v))**2,axis=0)))
  return dict(t=t,E=E,G=G,P=P,I=I,Gdot=2*(I-nu*P),W=E*G,omega_max=float(om),q=G/(2*E),tailG_fixed12=float(gm[g.k2>=144].sum()/G),tailG_fixed20=float(gm[g.k2>=400].sum()/G),tailG_near_cut=float(gm[np.max(abs(g.k),axis=0)>=.8*n/3].sum()/G),speed_max=float(speed),energy_nonlinear_defect=g.ip(v,N),divergence_max=float(np.max(abs(np.sum(g.k*v,axis=0)))))
 r=dict(label=label,n=n,dt_cap=dt,T=T,nu=nu,rows=rows,status='RUNNING')
 def save():
  (out/'trace.json').write_text(json.dumps(r,indent=2))
 rows.append(diag());save();j=0;next_sample=.01
 while t<T-1e-12:
  speed=float(np.max(np.sqrt(np.sum(g.inv(v)**2,axis=0))))
  h=min(dt,T-t,next_sample-t,.25*(2*np.pi/n)/max(speed,1e-15),.3/max(nu*float(g.k2[g.mask].max()),1e-15))
  if h<1e-9 or j>=200000:raise RuntimeError('step budget exhausted; no singularity inference')
  a=g.rhs(v,nu);b=g.rhs(v+h*a/2,nu);c=g.rhs(v+h*b/2,nu);d=g.rhs(v+h*c,nu);v=g.proj(v+h/6*(a+2*b+2*c+d));t+=h;j+=1
  if not np.isfinite(v).all():raise RuntimeError('nonfinite field; numerical failure, not singularity')
  if t>=next_sample-1e-12 or t>=T-1e-12:
   rows.append(diag());next_sample+=.01;r['steps']=j;save();print(json.dumps(rows[-1]),flush=True)
   if len(rows)%6==1 or t>=T-1e-12:np.savez_compressed(out/'checkpoint.npz',v=v,n=n,t=t,nu=nu)
 ts=np.array([x['t'] for x in rows]);D=np.array([nu*x['G'] for x in rows]);r['energy_balance_relative']=abs(rows[-1]['E']-rows[0]['E']+np.trapezoid(D,ts))/rows[0]['E']
 r['elapsed']=time.time()-start;r['status']='COMPLETED';save()
 # Separate from integration. Retain the completed trace even if the padded audit fails.
 if n<=128:r['tangent_final']=tangent(g,v,nu);save()
 else:r['tangent_final']='NOT_RUN_MEMORY_LIMIT';save()
 print(json.dumps({k:v for k,v in r.items() if k!='rows'}),flush=True)
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,default=.2);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--label',choices=['optimized','tg','random'],default='optimized');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
 g=Grid(24);opts=[optimize(g,s,144,.0005,35) for s in range(4)];base,info=max(opts,key=lambda x:x[1]['optimized']);(a.out/'optimization.json').write_text(json.dumps([i for v,i in opts],indent=2));x=np.arange(g.n)*2*np.pi/g.n;X,Y,Z=np.meshgrid(x,x,x,indexing='ij');tg=g.norm(g.proj(g.F(np.array([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),0*X]))),144)
 r=np.sqrt(g.k2);random=g.norm(g.proj(g.F(np.random.default_rng(42).standard_normal((3,g.n,g.n,g.n))))*((r<=6)&(r>0))*np.exp(-((r-3.5)/1.8)**2),144)
 v={'optimized':base,'tg':tg,'random':random}[a.label];np.savez_compressed(a.out/'initial.npz',v=v,n=g.n,G=144)
 print('OPTIMIZATION',info,flush=True);run(a.n,a.dt,a.T,a.nu,v,g,a.label,a.out)
if __name__=='__main__':main()
