"""Constrained ascent at t=0 only. All later runs are unforced."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json
import numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'systems-jet'))
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'systems_jet'))
import jet
jet.nu=.02
base=Path(__file__).parent
n=20;e=jet.engine(n)
P,F,inv,N,k,q=e['proj'],e['F'],e['inv'],e['N'],e['k'],e['q']
mask=e['mask']&(q<=12)&(q!=6)
low=mask&(q<6);hi=mask&(q>6)
def dot(a,b):return float(np.vdot(a,b).real)
def fit(v):
 v=P(v)*mask
 a=v*low;b=v*hi
 U=dot(a,a);V=dot(b,b);c=dot(a,q*a)/U;d=dot(b,q*b)/V
 p=(6-c)/(d-c)
 return a*np.sqrt((1-p)/U)+b*np.sqrt(p/V)
def val(u):
 lu=q*u;return dot(lu,N(u))-.02*dot(lu,lu)
def gradient(u):
 lu=q*u;v=inv(u);l=inv(lu)
 gu=inv(1j*k[:,None]*u[None,:]);gl=inv(1j*k[:,None]*lu[None,:])
 # (u·∇)Lu - (∇u)^T Lu, derivative index first
 adj=np.einsum('i...,ij...->j...',v,gl)-np.einsum('ij...,j...->i...',gu,l)
 g=P(q*N(u)+F(adj)-.04*q*q*u)*mask
 G=np.array([[dot(u,u),dot(u,lu)],[dot(u,lu),dot(lu,lu)]])
 a,b=np.linalg.solve(G,[dot(u,g),dot(lu,g)])
 return g-a*u-b*lu
def save(path,u):
 with open(path,'w') as f:
  for iz in range(n):
   for iy in range(n):
    for ix in range(n//2+1):
     if not mask[iz,iy,ix]:continue
     z=u[:,iz,iy,ix];freq=k[:,iz,iy,ix].astype(int)
     f.write(' '.join(map(str,freq))+' '+' '.join(str(v) for z0 in z for v in [z0.real,z0.imag])+'\n')
if __name__=='__main__':
 root=base.parent
 seed=(root/'normalization-search' if (root/'normalization-search').exists() else root/'normalization_search')
 u=fit(e['read'](seed/'severe.txt')); initial=val(u);hist=[initial]
 alpha=.05
 for i in range(500):
  g=gradient(u);g/=max(dot(g,g)**.5,1e-30)
  accepted=False
  for _ in range(25):
   v=fit(u+alpha*g);y=val(v)
   if y>hist[-1]+1e-13:
    hist.append(y);u=v;alpha=min(.2,alpha*1.1);accepted=True;break
   alpha*=.5
  if not accepted:break
 save(base/'target.txt',u)
 data=dict(U=dot(u,u),Z=dot(u,q*u),initial=initial,final=val(u),accepted=len(hist)-1,history=hist)
 (base/'search.json').write_text(json.dumps(data))
 print({k:v for k,v in data.items() if k!='history'},flush=True)
