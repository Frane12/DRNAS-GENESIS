"""Full periodic Fourier Galerkin replay, Miller optimum and signed pressure/renewal geometry.
The torus means are diagnostics only: R3 Sobolev constants not imposed here."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[v]='1'
import numpy as np
from scipy import fft
from scipy.linalg import eigh
import json,sys,time,hashlib
from pathlib import Path
BASE=Path(__file__).resolve().parent
class Mesh:
 def __init__(self,N):
  self.N=N;self.K=(N-1)//3
  self.k=np.array(np.meshgrid(np.fft.fftfreq(N)*N,np.fft.fftfreq(N)*N,np.fft.rfftfreq(N)*N,indexing='ij'))
  self.k2=np.sum(self.k**2,axis=0);self.inv=np.divide(1,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)
  self.mask=np.max(abs(self.k),axis=0)<=self.K
  self.wgt=np.ones(self.k2.shape)*2;self.wgt[:,:,0]=1
  if N%2==0:self.wgt[:,:,-1]=1
  self.kr=np.sqrt(self.k2)
  self.bands={'all':self.mask,'8-15':(self.kr>=8)&(self.kr<15)&self.mask,'5-15':(self.kr>=5)&(self.kr<15)&self.mask,'3-15':(self.kr>=3)&(self.kr<15)&self.mask,'8+':(self.kr>=8)&self.mask}
 def hat(self,u):return fft.rfftn(u,axes=(-3,-2,-1),norm='forward',workers=2)
 def real(self,u):return fft.irfftn(u,s=(self.N,)*3,axes=(-3,-2,-1),norm='forward',workers=2)
 def project(self,u):return (u-self.k*np.sum(self.k*u,axis=0)*self.inv)*self.mask
 def curl(self,u):return 1j*np.cross(self.k,u,axisa=0,axisb=0,axisc=0)
 def rot(self,a):return self.hat(np.cross(self.real(a),self.real(self.curl(a)),axisa=0,axisb=0,axisc=0))*self.mask
 def inner(self,a,b):return float(np.sum(self.wgt*np.real(np.sum(a.conj()*b,axis=0))))
 def init(self):
  raw=np.load(BASE/'opt09.npz');a=np.zeros((3,*self.k2.shape),complex)
  for k,v in zip(raw['modes'].T,raw['a'].T):
   if np.any(v):
    assert max(abs(k))<=self.K
    a[:,k[0]%self.N,k[1]%self.N,k[2]]=v
  assert abs(self.inner(a,a)-1)<1e-12
  return self.project(a)
 def M(self,a,weights):
  v=1j*(a[:,None]*self.k[None,:]+self.k[:,None]*a[None,:])
  return np.einsum('ijxyz,ikxyz,xyz->jk',v.conj(),v,weights,optimize=True).real
 def Md(self,a,ad,weights):
  v=1j*(a[:,None]*self.k[None,:]+self.k[:,None]*a[None,:])
  vp=1j*(ad[:,None]*self.k[None,:]+self.k[:,None]*ad[None,:])
  x=np.einsum('ijxyz,ikxyz,xyz->jk',v.conj(),vp,weights,optimize=True).real
  return x+x.T
 def rhs(self,a,nu):return self.project(self.rot(a))-nu*self.k2*a
 def diag(self,a,nu,t):
  w=self.curl(a);rot=self.rot(a);nonlin=self.project(rot);vis=-nu*self.k2*a
  fe=-1j*self.k*self.hat(.5*np.sum(self.real(a)**2,axis=0))*self.mask
  adv=rot+fe
  pressure=-self.k*np.sum(self.k*adv,axis=0)*self.inv*self.mask
  der=adv+pressure+vis
  E=self.inner(w,w)/2;K=self.inner(a,a)/2;out={'t':t,'E':E,'K':K,'rhs_closure':self.inner(der-nonlin-vis,der-nonlin-vis)**.5,'tailD':self.inner(a*self.k2*(np.max(abs(self.k),axis=0)>.8*self.K),a*self.k2)/self.inner(a*self.k2,a*self.k2),'bands':{}}
  R=np.pi*np.sqrt(1.5)
  for name,mask in self.bands.items():
   v=a*mask;Dv=[adv*mask,pressure*mask,vis*mask]
   D=self.inner(v*self.k2,v*self.k2)/2;Em=self.inner(v*self.kr,v*self.kr)/2
   if D<1e-19:continue
   w1=self.wgt*self.k2;wc=self.wgt*np.divide(1,self.kr,out=np.zeros_like(self.kr),where=self.kr>0)
   C=self.M(v,wc);B=self.M(v,w1)/(2*D)
   lam,ns=eigh(C,B);n=ns[:,0];lam0=float(lam[0])
   b=float(np.sqrt(np.linalg.det(B)*lam0))
   bet=b/(R*nu) # only a relative shape diagnostic on T3
   z=[];couplings=[];traces=[]
   for term in Dv:
    M1d=self.Md(v,term,w1);Cd=self.Md(v,term,wc);Dd=np.trace(M1d)/4;Bd=M1d/(2*D)-B*Dd/D
    z.append(.5*(np.trace(np.linalg.solve(B,Bd))+float(n@(Cd-lam0*Bd)@n)/lam0))
    couplings.append(ns[:,1:].T@(Cd-lam0*Bd)@n)
    traces.append([float(np.trace(Cd)),float(np.trace(M1d))])
   couplings=np.array(couplings);gap=lam[1:]-lam0
   gram=(couplings/(lam0*gap)**.5)@(couplings/(lam0*gap)**.5).T if np.min(gap)>1e-12*lam0 else np.zeros((3,3))
   Pself=self.inner(v*self.k2,self.project(self.rot(v)))
   Ptot=self.inner(v*self.k2,nonlin)
   G=np.einsum('ixyz,jxyz,xyz->ij',self.curl(v).conj(),self.curl(v),self.wgt,optimize=True).real/2
   w=self.curl(v);wd=self.curl(der*mask);Gt=np.einsum('ixyz,jxyz,xyz->ij',w.conj(),wd,self.wgt,optimize=True).real
   Gt=(Gt+Gt.T)/2
   out['bands'][name]=dict(D=D,E=Em,Pself=Pself,Ptot=Ptot,X=Ptot-Pself,visc=-2*nu*D,shape_b=b,beta_relative=bet,etaT3=Pself/(2*nu*D*bet),C=C.tolist(),B=B.tolist(),lambda_=lam.tolist(),n=(n/np.linalg.norm(n)).tolist(),relative_gap=float(gap[0]/lam0),beta_rate=z,force_trace=traces,R_axis=float(gram.sum()),R_force_gram=gram.tolist(),G=G.tolist(),Gprime=Gt.tolist(),Gprime_eigs=np.linalg.eigvalsh(Gt).tolist())
  return out
def run(N,dt,end,nu,out):
 g=Mesh(N);a=g.init();rows=[];step=0;t=0;clock=time.monotonic();sample=.0125;target=0
 while True:
  if t+1e-10>=target:
   d=g.diag(a,nu,t);rows.append(d);Path(out).write_text(json.dumps(dict(N=N,K=g.K,dt=dt,nu=nu,ic_sha256=hashlib.sha256((BASE/'opt09.npz').read_bytes()).hexdigest(),rows=rows),separators=(',',':')))
   if len(rows)%10==1:print(N,t,d['E']/rows[0]['E'],d['tailD'],round(time.monotonic()-clock,1),flush=True)
   target+=sample
  if t>=end-1e-10:break
  h=min(dt,end-t);a1=g.rhs(a,nu);a2=g.rhs(a+h*a1/2,nu);a3=g.rhs(a+h*a2/2,nu);a4=g.rhs(a+h*a3,nu);a+=h*(a1+2*a2+2*a3+a4)/6;t+=h;step+=1
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),sys.argv[5])
