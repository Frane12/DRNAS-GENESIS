#!/usr/bin/env python3
# Read existing DRNAS Record Lab spectral snapshots, no integration.
import numpy as np, pathlib as P, csv, re, json, sys
ROOT=P.Path(sys.argv[1] if len(sys.argv)>1 else 'shift-feedback')
paths=['shear32','shear32half','shear64','turns/tg32','turns/tg48']
rows=[]
for rel in paths:
 p=ROOT/rel
 params=dict(re.findall(r'^(N|K|nu)=(.+)$',(p/'parameters.txt').read_text(),re.M)); n=int(params['N']); K=int(params['K']); nu=float(params['nu'])
 axes=(np.fft.fftfreq(n,1/n),np.fft.fftfreq(n,1/n),np.fft.rfftfreq(n,1/n)); kz,ky,kx=np.meshgrid(*axes,indexing='ij'); k=[kx,ky,kz]; k2=sum(x*x for x in k); mask=(abs(kx)<=K)&(abs(ky)<=K)&(abs(kz)<=K)
 fft=lambda x:np.fft.rfftn(x,axes=(-3,-2,-1),norm='forward')
 inv=lambda x:np.fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),norm='forward')
 avg=lambda a:float(np.mean(a))
 cross=lambda a,b:np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 jidx=np.arange(-K,K+1)%n; xidx=np.arange(K+1)
 for m in csv.DictReader(open(p/'fields.csv')):
  raw=np.fromfile(p/m['file'],dtype='<f8').reshape((2*K+1,2*K+1,K+1,4,2)); coeff=raw[...,0]+1j*raw[...,1]
  h=np.zeros((4,n,n,n//2+1),complex);h[:,jidx[:,None,None],jidx[None,:,None],xidx[None,None,:]]=coeff.transpose(3,0,1,2)
  u=inv(h[:3]); A=np.stack([inv(1j*z*h[:3]) for z in k],axis=1); S=(A+A.swapaxes(0,1))/2
  oh=1j*cross(k,h[:3]); w=inv(oh); B=np.stack([inv(1j*z*oh) for z in k],axis=1)
  X=avg(np.sum(w*w,0)); N=avg(np.sum(B*B,axis=(0,1))); F=avg(np.einsum('i...,ij...,j...->...',w,S,w)); D=nu*N
  T1=0.
  for j in range(3):
   dA=np.stack([inv(-k[j]*z*h[:3]) for z in k],axis=1);dS=(dA+dA.swapaxes(0,1))/2
   T1+=avg(np.einsum('i...,ik...,k...->...',B[:,j],dS,w))
  T2=avg(np.einsum('ik...,ij...,kj...->...',S,B,B)); T3=-avg(np.einsum('jk...,ij...,ik...->...',S,B,B))
  lapw=inv(-k2*oh); M=avg(np.sum(lapw*lapw,0)); ksq=N/X; T=T1+T2+T3
  # Direct actual spectral time derivative, without running a time step.
  conv=np.einsum('j...,ij...->i...',u,A); ch=fft(conv)*mask; dot=sum(z*ch[j] for j,z in enumerate(k)); proj=ch-np.stack([z*np.divide(dot,k2,out=np.zeros_like(dot),where=k2>0) for z in k]); rhs=-proj-nu*k2*h[:3]; oht=1j*cross(k,rhs); Bt=np.stack([inv(1j*z*oht) for z in k],axis=1); Ndot_direct=2*avg(np.sum(B*Bt,axis=(0,1)))
  lapS=np.stack([inv(-1j*k2*z*h[:3]) for z in k],axis=1);lapS=(lapS+lapS.swapaxes(0,1))/2; T1_ibp=-.5*avg(np.einsum('i...,ij...,j...->...',w,lapS,w))
  row=dict(path=rel,file=m['file'],t=float(m['t']),Ngrid=n,K=K,nu=nu,X=X,X_saved=float(m['Z']),F=F,D=D,k2=ksq,T_heterogeneity=T1,T_component_stretch=T2,T_spatial_distortion=T3,T_geometry=T2+T3,T_sum=T,T1_ibp=T1_ibp,Nd=2*(T-nu*M),Nd_direct=Ndot_direct,scale_nonlinear=2*(T-ksq*F)/X,scale_diffusion=-2*nu*(M/X-ksq**2),scale_rate=2*(T-ksq*F)/X-2*nu*(M/X-ksq**2),div_rms=float(np.sqrt(avg(np.trace(A,axis1=0,axis2=1)**2))))
  rows.append(row)
  print(rel,m['file'],f't={row["t"]:.6g}', 'X err',f'{X-float(m["Z"]):.2e}', 'T1/T2/T3',*(f'{v:.6g}' for v in [T1,T2,T3]),'k2 rate nonlinear/visc/net',*(f'{row[v]:.6g}' for v in ['scale_nonlinear','scale_diffusion','scale_rate']),'dNerr',f'{row["Nd"]-Ndot_direct:.2e}')
P.Path('physics_gradient_geometry/results.json').write_text(json.dumps(rows,indent=2)+'\n')
