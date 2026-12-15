"""Shared Fourier Galerkin routines for EXIT63/64, extracted from the tested local test.py."""
import numpy as np
from scipy.fft import rfftn,irfftn
nu=.08; A=.2; T=2.4; b=.0015; eta=.0001; K=.5; a=nu-K*b-eta
class G:
 def __init__(self,N,L):
  self.N=N;self.L=L; f=np.fft.fftfreq(N,1/N);g=np.fft.rfftfreq(N,1/N);i=np.array(np.meshgrid(f,f,g,indexing='ij')); self.mask=(abs(i)<N/3).all(0);self.k=i*(2*np.pi/L);self.s2=(self.k**2).sum(0); self.r=np.sqrt(self.s2); self.ik2=np.divide(1,self.s2,out=np.zeros_like(self.s2),where=self.s2>0);self.ir=np.sqrt(self.ik2);self.w=np.full_like(self.r,2.);self.w[:,:,0]=1;self.w[:,:,-1]=1;self.valid=self.mask&(self.r>0);self.rr, self.idx=np.unique((i*i).sum(0)[self.valid].astype(int),return_inverse=True);self.rr=np.sqrt(self.rr)*(2*np.pi/L)
 def F(self,x):return rfftn(x,axes=(-3,-2,-1),norm='forward',workers=1)
 def I(self,x):return irfftn(x,s=(self.N,)*3,axes=(-3,-2,-1),norm='forward',workers=1)
 def P(self,x):
  y=(x-self.k*(np.sum(self.k*x,axis=0)*self.ik2))*self.mask;y[:,0,0,0]=0;return y
 def cross(self,x,y):return np.cross(x,y,axisa=0,axisb=0,axisc=0)
 def Nl(self,x):return self.P(self.F(self.cross(self.I(x),self.I(1j*self.cross(self.k,x)))))
 def chi(self,x,j):
  z=np.sqrt(np.sum(abs(x)**2,axis=0));weight={-1:self.ir,0:1,1:self.r}[j];return float(np.sum(self.w*z*weight))
 def ip(self,x,y):return float(np.sum(self.w*(x.conj()*y).real))
 def initial(self):
  out=[]
  for s,c,axis in zip((1,1,1.5),((0,0,0),(1,0,0),(0,1,1)),np.eye(3)):
   v=1j*A*s**3*(2*np.pi)**1.5/self.L**3*self.cross(self.k,axis[:,None,None,None])*np.exp(-.5*s*s*self.s2-1j*np.einsum('i,i...->...',c,self.k));out.append(self.P(v))
  return np.stack(out)
 def gamma(self,v):
  z=np.sqrt(np.sum(abs(v)**2,axis=0))*self.w;m=np.bincount(self.idx,weights=z[self.valid],minlength=len(self.rr));M=m.sum();s=self.rr[None,:]
  edges=np.linspace(0,M/a,129);l=edges[:-1,None];h=edges[1:,None];rho=np.minimum(np.minimum(l/s,s/h),1.);Lplus=(1-.29*rho*rho)@m;rt=np.clip(Lplus/(2*a),l[:,0],h[:,0]);up=float(np.max(rt*Lplus-a*rt*rt));r=self.rr[:,None];rho=np.minimum(r/s,s/r);disc=float(max(0,np.max(self.rr*((1+rho*rho)**-.5@m)-a*self.rr**2)))
  return float(M),float(M*M/(4*a)),up,disc
