import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,json
from scipy import fft
from pathlib import Path
p=Path(__file__).parent
n=20;k=np.array(np.meshgrid(*[np.fft.fftfreq(n)*n]*3,indexing='ij'));q=(k*k).sum(0);mask=(q>0)&(q<=12+1e-8)
low=mask&(q<6-1e-8);hi=mask&(q>6+1e-8);mask=low|hi
rng=np.random.default_rng(20261229);nu=.02
def proj(u):
 return (u-k*np.sum(k*u,axis=0)/np.where(q,q,1))*mask
def fit(a):
 a=proj(a);a0=a*low;a1=a*hi
 U0=np.sum(abs(a0)**2);U1=np.sum(abs(a1)**2)
 c0=np.sum(q*abs(a0)**2)/U0;c1=np.sum(q*abs(a1)**2)/U1
 p1=(6-c0)/(c1-c0);return a0*np.sqrt((1-p1)/U0)+a1*np.sqrt(p1/U1)
def fwd(x):return fft.fftn(x,axes=(-3,-2,-1),norm='forward')
def inv(x):return fft.ifftn(x,axes=(-3,-2,-1),norm='forward').real
def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
def measure(u):
 N=fwd(cross(inv(u),inv(1j*cross(k,u))))
 P=float(np.real(np.sum(q*np.conj(u)*N)));D=float(nu*np.sum(q*q*abs(u)**2))
 return P,D,P-D
c=[]
for i in range(256):
 a=fit(fwd(rng.standard_normal((3,n,n,n))))
 c.append((measure(a)[2],a))
c.sort(key=lambda x:x[0]);y,best=c[-1];median=c[len(c)//2][1].copy();j0=y
for i in range(700):
 amp=.18 if i<200 else .06 if i<500 else .025
 cand=fit(best+amp*fit(fwd(rng.standard_normal((3,n,n,n)))))
 val=measure(cand)[2]
 if val>y:best=cand;y=val
def save(name,u):
 # Fourier component order follows z,y,x in C++ but physical components x,y,z;
 # our k array axis 0,1,2 matches components. write reversed spatial axes only.
 with open(p/(name+'.txt'),'w') as f:
  for iz in range(n):
   for iy in range(n):
    for ix in range(n//2+1):
     if not mask[ix,iy,iz]:continue
     a=u[:,ix,iy,iz];freq=[int(round(k[j,ix,iy,iz])) for j in range(3)]
     f.write(' '.join(map(str,freq))+' '+' '.join(str(v) for z in a for v in [z.real,z.imag])+'\n')
 print(name,measure(u),'U',np.sum(abs(u)**2),'Z',np.sum(q*abs(u)**2),flush=True)
save('severe',best);save('negative',-best);save('median',median)
print('best initial',j0,'optimized',y)
