import json
from pathlib import Path
import numpy as np
from scipy.fft import fftn, ifftn

def run(n,dt,seed,nu=.02,T=.4):
 f=np.fft.fftfreq(n,1/n); k=np.array(np.meshgrid(f,f,f,indexing='ij')); q=np.sum(k*k,axis=0); r=np.sqrt(q); keep=(3*np.max(abs(k),axis=0)<n)&(q>0); den=np.where(q>0,q,1)
 fft=lambda x:fftn(x,axes=(-3,-2,-1),norm='forward',workers=2)
 inv=lambda x:ifftn(x,axes=(-3,-2,-1),norm='forward',workers=2).real
 def proj(x):return (x-k*np.sum(k*x,axis=0)/den)*keep
 def adv(x,y):
  v=inv(x);return proj(fft(sum(v[i]*inv(1j*k[i]*y) for i in range(3))))
 def norm(x):return float(np.linalg.norm(x.ravel()))
 def inner(x,y):return float(np.vdot(x.ravel(),y.ravel()).real)
 def rhs(u):return -adv(u,u)-nu*q*u
 rng=np.random.default_rng(seed);u=proj(fft(rng.normal(size=(3,n,n,n))))*(r<=5);u*=np.sqrt(5)/norm(u)
 out=[];steps=round(T/dt)
 for i in range(steps+1):
  if i%5==0 or i==steps:
   N=-adv(u,u)
   for K in (2,4):
    for Q in (K/3,K/2):
     a=u*(r<Q); b=u*((r>=Q)&(r<K)); z=u*((r>=K-Q)&(r<K)); h=u*(r>=K); mask=r>=K
     g=-(adv(a+b,a+b))*mask; ga=-(adv(a,z)+adv(z,a))*mask; gb=-adv(b,b)*mask
     d=inner(h,q*h); J=inner(h,N); sa=-inner(h,adv(h,a)); sb=-inner(h,adv(h,b)); f0=inner(h,g)
     out.append(dict(t=i*dt,K=K,Q=Q,E=norm(u)**2/2,F=norm(h)**2/2,J=J,D=d,source=norm(g),far_cross=norm(ga),near_self=norm(gb),near_edge=norm(z),far_far=norm(adv(a,a)*mask),source_residual=norm(g-ga-gb),tail_residual=abs(J-f0-sa-sb),sigma_far_power=sa,sigma_near_power=sb))
  if i==steps:break
  A=rhs(u);B=rhs(u+dt*A/2);C=rhs(u+dt*B/2);D=rhs(u+dt*C);u=proj(u+dt*(A+2*B+2*C+D)/6)
 return dict(n=n,dt=dt,nu=nu,seed=seed,records=out)
if __name__=='__main__':
 out=[run(16,.02,17),run(24,.02,17),run(24,.01,17)]
 Path(__file__).with_name('DRNAS_BLOCK_CLOSURE14_results.json').write_text(json.dumps(out,indent=2))
 for x in out:
  print(x['n'],x['dt'],len(x['records']),{k:max(y[k] for y in x['records']) for k in ('far_far','source_residual','tail_residual')})
