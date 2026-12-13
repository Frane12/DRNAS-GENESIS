import numpy as np
from scipy.fft import fftn,ifftn
from scipy.special import jv
import json, time

def run(n,nu,K,pert=0.,seed=17,dt_factor=1.):
 f=np.fft.fftfreq(n,1/n); k=np.array(np.meshgrid(f,f,f,indexing='ij')); q=(k*k).sum(0); r=np.sqrt(q); keep=(3*abs(k).max(0)<n)&(q>0); den=np.where(q>0,q,1); axes=(-3,-2,-1)
 fft=lambda x:fftn(x,axes=axes,norm='forward',workers=2)
 inv=lambda x:ifftn(x,axes=axes,norm='forward',workers=2).real
 def proj(x):return (x-k*(k*x).sum(0)/den)*keep
 def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 def dot(a,b):return float(np.vdot(a,b).real)
 def rhs(u):return proj(fft(cross(inv(u),inv(1j*cross(k,u)))))-nu*q*u
 x,y,z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij'); v=np.array([np.sin(K*y),np.zeros_like(x),3*np.sin(K*x)])
 if pert:
  # divergence-free perturbation varying in all three coordinates after projection
  v+=pert*np.array([np.sin(K*(y+z)),np.cos(K*(x+z)),np.sin(K*(x+y))])
 u=proj(fft(v)); dtmax=dt_factor*.12/(K*3); T=3/K; steps=int(np.ceil(T/dtmax)); dt=T/steps; tau=1/(nu*(2*K)**2); masks=[r<K,(r>=K)&(r<2*K),r>=2*K]; rows=[]; diag=[]
 def measure(u):return [dot(u,u)/2,K*dot(u,u*(r>=K))/(2*nu**2),2*K*dot(u,u*masks[2])/(2*nu**2)]
 def audit(u,t):
  a,c,h=[u*m for m in masks]; lo=a+c
  def adv(x,y):
   X=inv(x); return fft(sum(X[i]*inv(1j*k[i]*y) for i in range(3)))
  parts=[-dot(h,adv(a,c)),-dot(h,adv(c,a)),-dot(h,adv(c,c)),-dot(h,adv(h,lo))]; J=-dot(h,adv(u,u)); D=dot(h,q*h); R=D-(2*K)**2*dot(h,h)
  diag.append(dict(t=t,J=J,parts=parts,split_error=abs(J-sum(parts)),raw_error=abs(dot(h,rhs(u))-(J-nu*D)),low_low_error=abs(dot(h,adv(a,a))),R=R))
 rows.append(measure(u)); audit(u,0.)
 for i in range(1,steps+1):
  a=rhs(u); b=rhs(u+dt*a/2); c=rhs(u+dt*b/2); d=rhs(u+dt*c); u=proj(u+dt*(a+2*b+2*c+d)/6); rows.append(measure(u))
  if i in {steps//2,steps}:audit(u,i*dt)
 rows=np.array(rows); tt=np.arange(steps+1)*dt; H=rows[:,2]; M=max(rows[:,1]); s=np.maximum(tt-tau,0); net=H-np.exp(-2*(tt-s)/tau)*np.interp(s,tt,H); im=int(np.argmax(net)); return dict(n=n,nu=nu,K=K,pert=pert,steps=steps,dt=dt,T=T,tau=tau,E0=rows[0,0],Efinal=rows[-1,0],H0=H[0],M=M,beta=max(0.,float(net[im]/M)),beta_final=float(net[-1]/M),beta_t=tt[im],max_energy_increase=max(0.,float(np.max(np.diff(rows[:,0])))),diagnostics=diag)
if __name__=='__main__':
 out=[]
 for args in [(24,.001,1,0),(32,.001,1,0),(24,.01,1,0),(24,.001,1,.05),(32,.001,1,.05),(32,.001,1,0,17,.5),(32,.001,1,.05,17,.5)]:
  t=time.time(); result=run(*args); out.append(result); print({k:v for k,v in result.items() if k!='diagnostics'},'seconds',time.time()-t,flush=True); json.dump(out,open('/mnt/data/DRNAS_BLOCK_CLOSURE01_results.json','w'),indent=2)
 print('Euler analytic beta at t=3:',1.8*(1-jv(0,3)**2-2*jv(1,3)**2))

 # Rational certificate of the analytic periodic counterexample.
 from fractions import Fraction as F
 from math import factorial
 for n in (0,1):
  terms=[(-1)**j*F(3,2)**(2*j+n)/factorial(j)/factorial(j+n) for j in range(13)]
  lo=min(sum(terms[:12]),sum(terms)); hi=max(sum(terms[:12]),sum(terms))
  bound=F(261 if n==0 else 340,1000); assert -bound<lo<hi<bound
 assert F(9,2)*(1-F(261,1000)**2-2*F(340,1000)**2)>F(1775,1000)**2
 assert F(3,1000)**2*21**2/2 < F(45,1000)**2
 assert F(173,100)**2/F(5,2)>F(119,100)
 print('Analytic periodic counterexample: beta > 1.19')
