"""Independent floating Fourier Galerkin controls, not proof; full residual replay."""
import numpy as np
from scipy.fft import fftn,ifftn,fftfreq
from fractions import Fraction as F
import json,sys
from pathlib import Path
from check25 import initial,conv,picard,mul

def kernel(r,s,nu,t):
 return t*np.exp(-nu*r*t) if r==s else np.exp(-nu*r*t)*(-np.expm1(-nu*(s-r)*t))/(nu*(s-r))
def tf(sig,nu,t):
 ans=np.exp(-nu*sum(sig[0])*t)
 for r,s in sig[1]:ans*=kernel(r,s,nu,t)
 return ans
class Grid:
 def __init__(self,n):
  self.n=n; a=fftfreq(n,1/n);self.k=np.array(np.meshgrid(a,a,a,indexing='ij'));self.r=np.sum(self.k*self.k,axis=0);self.den=np.where(self.r==0,1,self.r);self.mask=np.all(3*np.abs(self.k)<n,axis=0);self.ax=(1,2,3)
 def transform(self,v):return fftn(v,axes=self.ax,workers=1,norm='forward')
 def inverse(self,v):return ifftn(v,axes=self.ax,workers=1,norm='forward').real
 def proj(self,v):return v-self.k*np.sum(v*self.k,axis=0)/self.den
 def field(self,terms,nu,t):
  a=np.zeros((3,self.n,self.n,self.n),complex)
  for (sig,q),v in terms.items():
   assert all(abs(j)<self.n//2 for j in q)
   a[(slice(None),)+tuple(j%self.n for j in q)]+=1j*np.array([float(x) for x in v])*tf(sig,nu,t)
  return a
 def nonlinear(self,u,rotation=False):
  p=self.inverse(u)
  if rotation:
   w=self.inverse(1j*np.cross(self.k,u,axisa=0,axisb=0,axisc=0));a=np.cross(p,w,axisa=0,axisb=0,axisc=0)
  else:
   a=-sum(p[j]*self.inverse(1j*self.k[j]*u) for j in range(3))
  return self.proj(self.transform(a))
 def norm(self,u,j=0):return np.sqrt(np.sum(np.abs(u)**2*self.r**j))
 def z(self,u,K):
  U=(self.r>=K*K/4); W=np.clip((self.r/K**2-1)/3,0,1); V=W-U/16; return max(0,float(np.sum(V*np.abs(u)**2)/2)),float(np.sum(U*np.abs(u)**2)/2)
def run(geo,A,h,K,nu,n,steps):
 a=initial(geo,F(A),F(h),K);b=picard(a,conv(a,a));v={**a,**b};f={key:mul(-1,x) for key,x in conv(v,v).items() if key[0][1]};nu=float(F(nu));T=1/(nu*K*K);dt=T/steps;g=Grid(n);u=g.field(a,nu,0);assert np.max(np.abs(u[:,~g.mask]))==0
 E0=[];E1=[];H0=[];zz=[];bb=[];div=0;energy=[]
 def rhs(u):return g.nonlinear(u)*g.mask-nu*g.r*u
 for i in range(steps+1):
  t=i*dt;ref=g.field(v,nu,t);heat=g.field(a,nu,t);E0.append(g.norm(u-ref));E1.append(g.norm(u-ref,1));H0.append(g.norm(u-heat));z,B=g.z(u,K);zz.append(z);bb.append(B);energy.append(g.norm(u)**2/2);div=max(div,np.max(np.abs(np.sum(g.k*u,axis=0))))
  if i<steps:
   k1=rhs(u);k2=rhs(u+dt*k1/2);k3=rhs(u+dt*k2/2);k4=rhs(u+dt*k3);u+=dt*(k1+2*k2+2*k3+k4)/6
 op=g.norm((g.nonlinear(u)-g.nonlinear(u,True))*g.mask)
 S=max(max(0,zz[j]-np.exp(-31/32*(j-i)/steps)*zz[i]) for j in range(steps+1) for i in range(j+1))/max(bb)
 # Full-output residual evaluated independently by FFT on 64^3. v_t-nu Delta v=N(a,a) by Duhamel.
 gg=Grid(64);defect=0
 for t in np.linspace(0,T,5):
  va=gg.field(a,nu,t);vv=gg.field(v,nu,t);ff=gg.field(f,nu,t);defect=max(defect,gg.norm(gg.nonlinear(va)-gg.nonlinear(vv)-ff))
 p=Path(__file__).parent/f'geo{geo}_{n}_{steps}.npz';np.savez_compressed(p,u=u)
 return dict(geo=geo,n=n,steps=steps,dt=dt,T=T,max_L2=max(E0),max_H1=max(E1),max_heat_L2=max(H0),sampled_action=S,operator_defect=op,full_residual_defect=defect,div=div,energy_increase=max(np.diff(energy)),file=p.name)
def common(x,y):
 a=np.load(Path(__file__).parent/x['file'])['u'];b=np.load(Path(__file__).parent/y['file'])['u'];n=x['n'];m=y['n'];k=(fftfreq(n,1/n).astype(int))%m;return float(np.linalg.norm(a-b[:,k[:,None,None],k[None,:,None],k[None,None,:]]))
def main():
 cases=[(1,'1/10','1/20',8,'2/25',40,48),(3,'1/100','1/20',4,'2/25',24,32)];rows=[];comp=[]
 exact=json.load(open(Path(__file__).parent/'results25.json'))['rows']
 for geo,A,h,K,nu,n,m in cases:
  ref=next(x for x in exact if x['geo']==geo and x['A']==A and x['h']==h and x['K']==K and x['nu']==nu and x['method']=='picard' and not x['soft']);assert ref['passed']
  rr=[]
  for N,steps in [(n,32),(n,64),(m,64)]:
   r=run(geo,A,h,K,nu,N,steps);assert r['max_L2']<=float(F(ref['E0'])) and r['max_H1']<=float(F(ref['E1']));rr.append(r);print(r,flush=True)
  comp.append(dict(geo=geo,time_L2=common(rr[0],rr[1]),space_common_L2=common(rr[1],rr[2])));rows+=rr
 out=dict(rows=rows,comparisons=comp);(Path(__file__).parent/'dns25.json').write_text(json.dumps(out,indent=2)+'\n');print(comp)
if __name__=='__main__':main()
