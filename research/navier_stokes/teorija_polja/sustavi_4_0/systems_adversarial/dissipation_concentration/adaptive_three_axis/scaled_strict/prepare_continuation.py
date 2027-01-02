"""Use EXACT endpoint integer coefficients of accepted previous slab; no re-quantization of start."""
import numpy as np,sys,json
from scipy import fft
from fractions import Fraction as F
from pathlib import Path
src=sys.argv[1];h=F(sys.argv[2]);out=sys.argv[3];nu=F(1,10000)
with open(src,'rb') as f:K,T,B,N=map(int,np.fromfile(f,'<i4',4))
D=1<<B;d=2*K+1
c=np.memmap(src,dtype='<i8',mode='r',offset=16,shape=(T,d,d,d,3,2));a0=c.sum(axis=0,dtype=np.int64)
u=(a0[...,0]+1j*a0[...,1]).transpose(3,0,1,2)/D
k=np.array(np.broadcast_arrays(np.arange(-K,K+1)[:,None,None],np.arange(-K,K+1)[None,:,None],np.arange(-K,K+1)[None,None,:]));q=np.sum(k*k,axis=0)
kf=np.array(np.broadcast_arrays(*[np.rint(fft.fftfreq(N)*N).reshape([1]*j+[-1]+[1]*(2-j)) for j in range(3)]));qf=np.sum(kf*kf,0);idx=np.ix_(*[np.arange(-K,K+1)%N]*3)
def project(a,k,q):
 d=np.divide(np.sum(k*a,0),q,out=np.zeros(q.shape,complex),where=q>0);return a-k*d
def phys(v):
 a=np.zeros((3,N,N,N),complex);a[(slice(None),)+idx]=v
 return fft.ifftn(a,axes=(1,2,3),norm='forward',workers=1).real
def rhs(v):
 w=1j*np.cross(k,v,axisa=0,axisb=0,axisc=0)
 f=fft.fftn(np.cross(phys(v),phys(w),axisa=0,axisb=0,axisc=0),axes=(1,2,3),norm='forward',workers=1)
 return project(f,kf,qf)[(slice(None),)+idx]-float(nu)*q*v
def quant(v):
 A=np.divide(1j*np.cross(k,v,axisa=0,axisb=0,axisc=0),q,out=np.zeros_like(v),where=q>0)
 re=np.rint(D*A.real).astype(np.int64);im=np.rint(D*A.imag).astype(np.int64)
 for x in range(-K,K+1):
  for y in range(-K,K+1):
   for z in range(-K,K+1):
    if (x,y,z)<(0,0,0):re[:,x+K,y+K,z+K]=re[:,-x+K,-y+K,-z+K];im[:,x+K,y+K,z+K]=-im[:,-x+K,-y+K,-z+K]
 return np.stack((-np.cross(k,im,axisa=0,axisb=0,axisc=0),np.cross(k,re,axisa=0,axisb=0,axisc=0)),axis=-1).transpose(1,2,3,0,4)
f0=rhs(u);v2=u+float(h)/2*f0;f2=rhs(v2);v3=u+float(h)/2*f2;f3=rhs(v3);v4=u+float(h)*f3;f4=rhs(v4)
ub=u+float(h)/6*(f0+2*f2+2*f3+f4);f1=rhs(ub)
b=quant(ub);d0=quant(float(h)*f0);d1=quant(float(h)*f1)
coef=np.stack([a0,d0,3*(b-a0)-2*d0-d1,2*(a0-b)+d0+d1])
assert np.array_equal(coef[0],a0);assert np.array_equal(coef.sum(0),b)
with open(out,'wb') as f:np.array([K,4,B,N],dtype='<i4').tofile(f);coef.astype('<i8').tofile(f)
print(json.dumps(dict(status='PASS',previous=Path(src).name,exact_start_equals_previous_end=True,h=str(h))))
