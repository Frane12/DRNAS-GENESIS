#!/usr/bin/env python3
"""Orthogonal pressure/transport/planar tensor decomposition, actual archived fields."""
import numpy as np,csv,re,json,hashlib
from pathlib import Path
out=Path(__file__).parent
rows=[]
def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def dot(a,b):return np.sum(a*b,axis=0)
def ip(a,b):return float(np.mean(dot(a,b)))
def frob(A,B):return np.sum(A*B,axis=(0,1))
def prod(A,B):return np.einsum('ij...,jk...->ik...',A,B)
def mv(A,v):return np.einsum('ij...,j...->i...',A,v)
def sym(A):return (A+A.swapaxes(0,1))/2
def outer(a,b):return a[:,None]*b[None,:]
def trace(A):return np.sum(np.stack([A[i,i] for i in range(3)]),axis=0)
I=np.eye(3)[:,:,None,None,None]
def dev(A):return A-I*trace(A)/3
for name in ['n80half','n96']:
 p=Path('physics_singular_stress/adversarial')/name
 pm=dict(re.findall(r'^(N|K|nu)=(.+)$',(p/'parameters.txt').read_text(),re.M));Kcut=int(pm['K']);nu=float(pm['nu']);n=4*Kcut+2
 kz,ky,kx=np.meshgrid(np.fft.fftfreq(n,1/n),np.fft.fftfreq(n,1/n),np.fft.rfftfreq(n,1/n),indexing='ij')
 k=np.stack([kx,ky,kz]);k2=dot(k,k);kmag=np.sqrt(k2);unit=np.divide(k,kmag,out=np.zeros_like(k),where=kmag>0)
 fft=lambda x:np.fft.rfftn(x,axes=(-3,-2,-1),norm='forward')
 inv=lambda x:np.fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),norm='forward')
 grad=lambda h:np.stack([inv(1j*z*h) for z in k],axis=1)
 idx=np.arange(-Kcut,Kcut+1)%n;ix=np.arange(Kcut+1)
 for m in csv.DictReader(open(p/'fields.csv')):
  fname=m['file']
  if name=='n80half' and fname not in ['initial.f64','record_1.f64']:continue
  if name=='n96' and fname not in ['record_1.f64','end.f64']:continue
  raw=np.fromfile(p/fname,dtype='<f8').reshape((2*Kcut+1,2*Kcut+1,Kcut+1,4,2))
  h=np.zeros((3,n,n,n//2+1),complex)
  h[:,idx[:,None,None],idx[None,:,None],ix[None,None,:]]=(raw[...,:3,0]+1j*raw[...,:3,1]).transpose(3,0,1,2)
  u=inv(h);A=grad(h);S=sym(A);oh=1j*cross(k,h);omega=inv(oh);X=ip(omega,omega);w=omega/np.sqrt(X)
  B=grad(oh/np.sqrt(X));K=float(np.mean(frob(B,B)));f=-trace(prod(B,B));q=trace(prod(A,A));qh=fft(q);qp=np.divide(qh,k2,out=np.zeros_like(qh),where=k2>0);pressure=inv(qp)
  d=nu*inv((K-k2)*oh/np.sqrt(X));dsq=ip(d,d);P=ip(omega,mv(S,omega));alpha=P/X
  T=outer(u,u);Th=fft(T);Tdh=dev(Th);Tdn=mv(Tdh,unit);ax=dot(unit,Tdn);v=Tdn-unit*ax
  Hproj=(1.5*ax)*(outer(unit,unit)-I/3)*(k2>0)
  Vproj=(outer(unit,v)+outer(v,unit))*(k2>0)
  planar=Tdh-Hproj-Vproj # zero mode deliberately kept separately
  zero=Tdh[:,:,0,0,0].copy();planar[:,:,0,0,0]=0
  TD=dev(T);u4=float(np.mean(dot(u,u)**2));scalar=inv(ax)
  # actual Leray nonlinear tangent, independent of the tensor off-diagonal projection
  conv=fft(mv(A,u));dd=dot(k,conv);Nh=-(conv-k*np.divide(dd,k2,out=np.zeros_like(dd),where=k2>0))
  ph=np.divide(1j*dd,k2,out=np.zeros_like(dd),where=k2>0) # div conv: i*k.conv, -Delta p=div conv
  N=inv(Nh);C=inv(np.divide(1j*cross(k,Nh),k2,out=np.zeros_like(Nh),where=k2>0))
  c2=ip(C,C);pressure2=float(np.mean(scalar*scalar));plane=inv(planar);plane2=float(np.mean(frob(plane,plane)));zero2=float(np.sum(abs(zero)**2))
  lam=c2/(nu**2*X);Pspec=ip(inv(k2*h),N);Ptan=-np.sqrt(X)/nu*ip(d,C)
  # actual full Hessian-pressure receiver, its pressure-potential current, and shared source cap
  pwork=float(np.mean(pressure*f))
  pwork_h=0.
  for i in range(3):
   for j in range(3):pwork_h+=float(np.mean(w[i]*w[j]*inv(k[i]*k[j]*qp)))
  kinetic=float(np.mean(dot(u,u)*f))/3
  residual=pwork+kinetic
  fnorm=float(np.sqrt(np.mean(f*f)))
  naive=(2/3)*np.sqrt(u4)*fnorm
  cap_from_T=np.sqrt(max(0.,4*u4/9-4*c2/3-2*plane2/3-2*zero2/3))*fnorm
  actual_cap=np.sqrt(pressure2)*fnorm
  projected_residual=float(np.mean(-scalar*f))
  jointLHS=1.5*residual**2/(fnorm**2) + 2*(nu**2*X*alpha**2/dsq) + plane2+zero2
  row=dict(f_norm=fnorm,p_w=pwork,p_w_direct_H=pwork_h,f_mean=float(np.mean(f)),kinetic_trace=kinetic,
    pressure_residual=residual,pressure_residual_projection=projected_residual,
    naive_pressure_cap=naive,shared_pressure_cap=cap_from_T,actual_pressure_cap=actual_cap,
    cap_ratio=cap_from_T/naive if naive>0 else None,joint_LHS=jointLHS,joint_RHS=2*u4/3,
    path=name,file=fname,t=float(m['t']),grid=int(pm['N']),pad=n,nu=nu,X=X,K=K,
    alpha=alpha,P=P,Pspec=Pspec,Ptangent=Ptan,energy_neutral=ip(u,N),
    velocity4=u4,source_tensor2=float(np.mean(frob(TD,TD))),pressure_axial_fraction=1.5*pressure2/(2*u4/3),transport_share_fraction=2*c2/(2*u4/3),
    plane_share_fraction=plane2/(2*u4/3),zero_mode_fraction=zero2/(2*u4/3),
    transport2=c2,lambda_transport=lam,dsq=dsq,required_dsq=alpha**2/lam if lam>0 else 0,
    d_angle=-ip(d,C)/np.sqrt(dsq*c2) if dsq*c2>0 else None,
    split_error=2*u4/3-1.5*pressure2-2*c2-plane2-zero2,
    transverse_projection_error=float(np.mean(dot(inv(1j*v),inv(1j*v))))-c2,
    SHA256=hashlib.sha256((p/fname).read_bytes()).hexdigest())
  rows.append(row);(out/'results.json').write_text(json.dumps(rows,indent=2)+'\n')
  print(name,fname,'p-work, residual, naive/shared cap',pwork,residual,naive,cap_from_T,'closure',pwork-pwork_h,residual-projected_residual,cap_from_T-actual_cap,'share P/T/plane/zero',row['pressure_axial_fraction'],row['transport_share_fraction'],row['plane_share_fraction'],row['zero_mode_fraction'],'P errors',P-Pspec,P-Ptan,'split',row['split_error'],'d²/required',dsq,row['required_dsq'],flush=True)
  del A,S,T,Th,Tdh,TD,Hproj,Vproj,planar,plane,h,N,Nh,conv,d,w,omega,oh,C,B,f,q,qh,qp,pressure
