"""Navier-Stokes signed cross-scale test."""
import numpy as np
from scipy import fft
import pathlib, csv, json, hashlib, sys, time
from math import sqrt
ROOT=pathlib.Path(__file__).resolve().parent
CASES={'hold36':48,'hold48':64,'hold_dt':48,'hold72':96}
BETA=.07001400420140048
C0=4/(3*sqrt(6))
CUTS=[(.25,.25),(.8,.8),(1.5,3)]
def rft(a):return fft.rfftn(a,axes=(-3,-2,-1),norm='forward')
def inv(a):return fft.irfftn(a,axes=(-3,-2,-1),norm='forward')
def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def dot(a,b):return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def pairs(a,b):return a.real*b.real+a.imag*b.imag
def inner(a,b):return pairs(a[0],b[0])+pairs(a[1],b[1])+pairs(a[2],b[2])
def checksum(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for block in iter(lambda:f.read(2**20),b''): h.update(block)
 return h.hexdigest()

import tempfile
def solve(case): 
 N=36 if case=='hold_dt' else int(case[4:])
 M=(N-1)//3
 nu=.0025; dt=.00625 if case=='hold_dt' else .0125
 k=np.array(np.meshgrid(*([np.rint(fft.fftfreq(N)*N)]*2),np.arange(N//2+1),indexing='ij'))
 k2=dot(k,k); mask=(np.max(abs(k),axis=0)<=M)&(k2>0)
 cut=(slice(None),)+np.ix_(np.arange(-M,M+1),np.arange(-M,M+1),np.arange(M+1))
 w=np.full((1,1,N//2+1),2.);w[...,0]=w[...,-1]=1.
 scale=mask/np.maximum(k2,1.)
 def pro(a):return a*mask-k*(dot(k,a)*scale)
 def rhs(v):return pro(rft(cross(inv(v),inv(1j*cross(k,v)))))-nu*k2*v
 x,y,z=np.meshgrid(*([2*np.pi*np.arange(N)/N]*3),indexing='ij')
 v=pro(rft(np.stack([np.sin(y),.2*np.sin(z+.2),np.sin(x)])))
 tic=time.time()
 indices=k2[cut[1:]].astype(int).ravel()
 ww=w[:,:,:M+1]
 def shell(v):return np.bincount(indices,weights=(ww*v).ravel(),minlength=3*M*M+1)
 def sample(t,u,r,n):
  v=u[cut]
  e=shell(inner(v,v))*.5
  flux=shell(inner(v,r[cut]+nu*k2[cut[1:]]*v))
  assert abs(flux.sum())<2e-10
  assert abs(np.sum(e[1:])-e.sum())<1.e-14
  result.append((t,e,flux,n))
  return float(2*(e@np.arange(len(e))))
 from scipy.optimize import brentq
 result=[];rec=0;z=1.02
 def norm(u):return np.sum(k2*inner(u,u)*w)
 for i in range(round(6/dt)+1):
  a=rhs(v)
  if i%40==0:print(case,i,i*dt,round(time.time()-tic,2),norm(v),flush=True)
  if i and norm(v)>=2**(rec+1)*z:
   rec+=1
   def curve(r):
    return (1-3*r*r+2*r**3)*old+(3*r*r-2*r**3)*v+dt*r*(1-r)*((1-r)*first-r*a)
   h=brentq(lambda r:norm(curve(r))-z*2**rec,0,1)
   q=curve(h)
   sample((i-1+h)*dt,q,rhs(q),rec)
   print('Record',rec,result[-1][0],flush=True)
   if rec==3:break
  sample(i*dt,v,a,0)
  b=rhs(v+a*dt/2); c=rhs(v+b*dt/2); d=rhs(v+dt*c)
  old=v;first=a
  v=pro(v+dt/6*(a+2*b+2*c+d))
 assert rec==3
 t,e,p,n=map(np.asarray,zip(*result))
 np.savez_compressed(ROOT/(case+'.npz'),t=t,e=e,p=p,hit=n,nu=nu)
 print('done',case,time.time()-tic,flush=True)
if __name__=='__main__':solve(sys.argv[1])
