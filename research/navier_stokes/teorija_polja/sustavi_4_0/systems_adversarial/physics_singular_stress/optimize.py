#!/usr/bin/env python3
"""Finite-band adverse initial-data optimization, never modifies evolution."""
import numpy as np, json, pathlib as P
n=24;K=4;nu=.01;Z0=1000.
axes=(-3,-2,-1)
kz,ky,kx=np.meshgrid(np.fft.fftfreq(n,1/n),np.fft.fftfreq(n,1/n),np.fft.rfftfreq(n,1/n),indexing='ij')
k=np.array([kx,ky,kz]);l=np.sum(k*k,0)
w=np.ones_like(l)*2;w[:,:,0]=1;w[:,:,-1]=1
mask=(np.max(abs(k),axis=0)<=K)&(l>0)
fft=lambda v: np.fft.rfftn(v,axes=axes,norm='forward')
inv=lambda v: np.fft.irfftn(v,s=(n,n,n),axes=axes,norm='forward')
avg=lambda a:float(np.mean(a))
def project(a):
 return (a-k*np.divide(np.sum(k*a,0),l,out=np.zeros_like(a[0]),where=l>0))*mask
def inner(a,b):return float(np.sum(w*np.sum(np.real(np.conj(a)*b),0)))
def znorm(a):return np.sqrt(inner(a,l*a))
def normalize(a):return a*np.sqrt(2*Z0)/znorm(a)
def calc(a,grad=False):
 u=inv(a);Lu=inv(l*a)
 A=np.stack([inv(1j*ki*a) for ki in k],axis=1)
 conv=np.einsum('j...,ij...->i...',u,A);ch=fft(conv)
 F=-inner(l*a,ch);D=nu*inner(l*a,l*a)
 if not grad:return F-D,F,D
 dLu=np.stack([inv(1j*ki*l*a) for ki in k],axis=1)
 g=project(-l*ch-fft(np.einsum('ij...,i...->j...',A,Lu))+fft(np.einsum('j...,ij...->i...',u,dLu))-2*nu*l*l*a)
 G=np.divide(g,l,out=np.zeros_like(g),where=l>0)
 G-=a*(inner(a,l*G)/(2*Z0))
 return F-D,F,D,G,g
out=P.Path(__file__).parent
records=[];best=None
for seed in range(4):
 rng=np.random.default_rng(seed);a=normalize(project(fft(rng.normal(size=(3,n,n,n)))))
 J,F,D,G,g=calc(a,True)
 h=project(fft(rng.normal(size=(3,n,n,n))));h=h/znorm(h)
 e=.0001
 fd=(calc(a+e*h)[0]-calc(a-e*h)[0])/(2*e)
 exact=inner(g,h)
 err=abs(fd-exact)/max(1.,abs(fd),abs(exact));assert err<1e-5,(fd,exact,err)
 initial=J
 for it in range(120):
  J,F,D,G,g=calc(a,True)
  d=G*np.sqrt(2*Z0)/max(znorm(G),1e-300)
  step=.12
  for line in range(18):
   b=normalize(a+step*d);q=calc(b)[0]
   if q>J:break
   step/=2
  if q<=J:break
  a=b
 J,F,D=calc(a);rec=dict(seed=seed,iterations=it+1,initial=initial,J=J,F=F,D=D,U=inner(a,a),Z=inner(a,l*a)/2,gradient_check=err)
 records.append(rec);print(rec,flush=True)
 if best is None or J>best[0]:best=(J,a.copy(),seed)
a=best[1]
# Export actual real Hermitian rfft coefficients; 3D support and all vector components.
with open(out/'initial.tsv','w') as f:
 for z in range(-K,K+1):
  for y in range(-K,K+1):
   for x in range(K+1):
    v=a[:,z%n,y%n,x]
    f.write(' '.join(map(str,[x,y,z]+[val for c in v for val in (c.real,c.imag)]))+'\n')
axis_energy=[inner(a*(abs(ki)>0),l*a) for ki in k]
(out/'optimization.json').write_text(json.dumps(dict(K=K,nu=nu,Z0=Z0,best_seed=best[2],axis_dependent_Z=axis_energy,records=records),indent=2)+'\n')
