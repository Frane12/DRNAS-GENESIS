#!/usr/bin/env python3
"""Instantaneous continuum/Galerkin RHS at archived periodic fields; no time steps."""
import numpy as np, pathlib as P, csv, re, json, sys
root=P.Path(sys.argv[1] if len(sys.argv)>1 else 'shift-feedback')
out=P.Path(sys.argv[2] if len(sys.argv)>2 else 'physics_geometry_dynamics/results.json')
def prod(a,b): return np.einsum('ik...,kj...->ij...',a,b)
def T(a): return a.swapaxes(0,1)
def sym(a): return (a+T(a))/2
def pair(a,b): return float(np.mean(np.sum(a*b,axis=(0,1))))
def cross(a,b): return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
rows=[]
for rel in ['shear32','shear32half','shear64','turns/tg32','turns/tg48']:
 p=root/rel
 pm=dict(re.findall(r'^(N|K|nu)=(.+)$',(p/'parameters.txt').read_text(),re.M)); K=int(pm['K']); nu=float(pm['nu']); n=4*K+2
 kz,ky,kx=np.meshgrid(np.fft.fftfreq(n,1/n),np.fft.fftfreq(n,1/n),np.fft.rfftfreq(n,1/n),indexing='ij')
 k=[kx,ky,kz]; k2=sum(z*z for z in k); mask=(abs(kx)<=K)&(abs(ky)<=K)&(abs(kz)<=K)
 fft=lambda x:np.fft.rfftn(x,axes=(-3,-2,-1),norm='forward')
 inv=lambda x:np.fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),norm='forward')
 grad=lambda h:np.stack([inv(1j*z*h) for z in k],axis=1)
 proj=lambda c:c-np.stack([z*np.divide(sum(kk*c[j] for j,kk in enumerate(k)),k2,out=np.zeros_like(c[0]),where=k2>0) for z in k])
 idx=np.arange(-K,K+1)%n; ix=np.arange(K+1)
 for m in csv.DictReader(open(p/'fields.csv')):
  raw=np.fromfile(p/m['file'],dtype='<f8').reshape((2*K+1,2*K+1,K+1,4,2))
  h=np.zeros((4,n,n,n//2+1),complex)
  h[:,idx[:,None,None],idx[None,:,None],ix[None,None,:]]=(raw[...,0]+1j*raw[...,1]).transpose(3,0,1,2)
  u=inv(h[:3]); A=grad(h[:3]); S=sym(A); Om=A-S
  wh=1j*cross(k,h[:3]); w=inv(wh); B=grad(wh); M=prod(B,T(B)); N=prod(T(B),B); C=M-N
  J=np.empty_like(B)
  for j in range(3): J[:,j]=np.einsum('ik...,k...->i...',sym(grad(1j*k[j]*h[:3])),w)
  q=np.sum(A*T(A),axis=(0,1)); qh=fft(q)
  ph=np.divide(qh,k2,out=np.zeros_like(qh),where=k2>0)
  Hp=np.stack([np.stack([inv(-ki*kj*ph) for kj in k]) for ki in k])
  dC=lambda b:prod(b,T(B))+prod(B,T(b))-prod(T(b),B)-prod(T(B),b)
  dBstretch=prod(S,B)-prod(B,S)
  dBrot=-prod(B,Om)
  dBvis=nu*grad(-k2*wh)
  stretch=-pair(prod(S,S),C)+pair(S,dC(dBstretch))
  rotation=-pair(prod(Om,Om),C)+pair(S,dC(dBrot))
  pressure=-pair(Hp,C)
  heterogeneity=pair(S,dC(J))
  viscosity=pair(nu*sym(grad(-k2*h[:3])),C)+pair(S,dC(dBvis))
  total=stretch+rotation+pressure+heterogeneity+viscosity
  ch=fft(np.einsum('j...,ij...->i...',u,A))
  rhs=-proj(ch)-nu*k2*h[:3]
  def deriv(rhs):
   return pair(sym(grad(rhs)),C)+pair(S,dC(grad(1j*cross(k,rhs))))
  direct=deriv(rhs); galerkin=deriv(rhs*mask)
  row=dict(path=rel,file=m['file'],t=float(m['t']),grid=int(pm['N']),padded=n,geometry=pair(S,C),stretch=stretch,rotation=rotation,pressure=pressure,heterogeneity=heterogeneity,viscosity=viscosity,total=total,direct_full=direct,direct_galerkin=galerkin,closure=total-direct,galerkin_difference=galerkin-direct,pressure_vortex_production=-pair(Hp,np.einsum("i...,j...->ij...",w,w)),pressure_trace_rms=float(np.sqrt(np.mean((np.trace(Hp,axis1=0,axis2=1)+q)**2))))
  rows.append(row); print(rel,m['file'], ' '.join(f'{key}={row[key]:+.6g}' for key in ['geometry','stretch','rotation','pressure','heterogeneity','viscosity','total','closure','galerkin_difference']),flush=True)
out.write_text(json.dumps(rows,indent=2)+'\n')
