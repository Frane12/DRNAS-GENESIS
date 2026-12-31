#!/usr/bin/env python3
"""Actual full Poisson pressure projection at archived periodic Fourier fields."""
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
def proj(v,c):return v-c*dot(c,v)
def trace(A):return np.sum(np.stack([A[i,i] for i in range(3)]),axis=0)
I=np.eye(3)[:,:,None,None,None]
def dev(A):return A-I*trace(A)/3
for name in ['n80half','n96']:
 p=Path('physics_singular_stress/adversarial')/name
 pm=dict(re.findall(r'^(N|K|nu)=(.+)$',(p/'parameters.txt').read_text(),re.M));Kcut=int(pm['K']);nu=float(pm['nu']);n=2*(5*Kcut//2+2)
 kz,ky,kx=np.meshgrid(np.fft.fftfreq(n,1/n),np.fft.fftfreq(n,1/n),np.fft.rfftfreq(n,1/n),indexing='ij')
 k=[kx,ky,kz];k2=sum(z*z for z in k)
 fft=lambda x:np.fft.rfftn(x,axes=(-3,-2,-1),norm='forward')
 inv=lambda x:np.fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),norm='forward')
 grad=lambda h:np.stack([inv(1j*z*h) for z in k],axis=1)
 M=lambda i,j:(np.divide(k[i]*k[j],k2,out=np.zeros_like(k2),where=k2>0)-(1/3 if i==j else 0))*(k2>0)
 def dual(T):
  z=np.zeros_like(k2,dtype=complex)
  for i in range(3):
   for j in range(i,3):z+=(1 if i==j else 2)*M(i,j)*fft(T[i,j])
  return z
 idx=np.arange(-Kcut,Kcut+1)%n;ix=np.arange(Kcut+1)
 for m in csv.DictReader(open(p/'fields.csv')):
  fname=m['file']
  if name=='n80half' and fname not in ['initial.f64','record_1.f64']:continue
  if name=='n96' and fname not in ['record_1.f64','end.f64']:continue
  raw=np.fromfile(p/fname,dtype='<f8').reshape((2*Kcut+1,2*Kcut+1,Kcut+1,4,2))
  h=np.zeros((3,n,n,n//2+1),complex)
  h[:,idx[:,None,None],idx[None,:,None],ix[None,None,:]]=(raw[...,:3,0]+1j*raw[...,:3,1]).transpose(3,0,1,2)
  u=inv(h);A=grad(h);S=sym(A);oh=1j*cross(k,h);omega=inv(oh);X=ip(omega,omega);w=omega/np.sqrt(X)
  q=trace(prod(A,A));qhat=fft(q);ph=np.divide(qhat,k2,out=np.zeros_like(qhat),where=k2>0)
  H=np.stack([np.stack([-inv(k[i]*k[j]*ph) for j in range(3)]) for i in range(3)])
  Hdev=dev(H);W=dev(4*prod(S,S)+outer(omega,omega));Sw=mv(S,omega)
  q2=float(np.mean(q*q));W2=float(np.mean(frob(W,W)));hd2=float(np.mean(frob(Hdev,Hdev)));sw2=ip(Sw,Sw)
  MW=inv(dual(W));null=inv(dual(W+Hdev));combW=float(np.mean(frob(W,Hdev)))
  directP=ip(omega,Sw);betchov=-4/3*float(np.mean(trace(prod(prod(S,S),S))))
  row=dict(path=name,file=fname,t=float(m['t']),grid=int(pm['N']),pad=n,nu=nu,X=X,
   q2=q2,W2=W2,Hdev2=hd2,Somega2=sw2,fraction=hd2/W2,
   projection_L2=float(np.sqrt(np.mean((MW-2*q/3)**2))),
   null_projection_L2=float(np.sqrt(np.mean(null**2))),
   norm_identity_error=W2-8/3*q2-8*sw2,
   hessian_pair_error=combW+2/3*q2,
   null_norm_error=float(np.mean(frob(W+Hdev,W+Hdev)))-2*q2-8*sw2,
   P=directP,P_betchov=betchov,P_error=directP-betchov,
   SHA256=hashlib.sha256((p/fname).read_bytes()).hexdigest())
  del W,MW,null,Sw,omega
  # The actual all-channel pressure receiver from M2, without moving masks.
  B=grad(oh/np.sqrt(X));K=float(np.mean(frob(B,B)));S_w=mv(S,w);alpha=ip(w,S_w);b=alpha-nu*K;r=S_w-alpha*w
  conv=fft(mv(A,u));div=sum(kk*conv[i] for i,kk in enumerate(k));rhs=-(conv-np.stack([kk*np.divide(div,k2,out=np.zeros_like(div),where=k2>0) for kk in k]))-nu*k2*h
  wt=inv(1j*cross(k,rhs))/np.sqrt(X);wt-=ip(wt,w)*w
  psi_hat=dual(outer(w,w));psi=inv(psi_hat);gradpsi=np.stack([inv(1j*k[i]*psi_hat) for i in range(3)]);ugradpsi=dot(u,gradpsi)
  ut=inv(rhs);At=grad(rhs);qt=2*trace(prod(A,At));Dp_half_direct=float(np.mean(psi*qt))/2-ip(mv(Hdev,w),wt)
  tangent_source=-ip(gradpsi,mv(A,ut));tangent_receiver=-ip(mv(Hdev,w),wt)
  Dp_half_tangent=tangent_source+tangent_receiver;del At,qt,ut,gradpsi
  w2=dot(w,w);valid=w2>1e-18*max(1.,float(w2.max()));v=w/np.sqrt(np.where(valid,w2,1.));v*=valid
  a=dot(v,mv(S,v));xi=proj(mv(S,v),v);P=I-outer(v,v)
  C0=S-outer(v,mv(S,v))-outer(mv(S,v),v)+outer(v,v)*a+P*a/2
  Tshape=1.5*sym(outer(r,w))+w2*(sym(outer(xi,v))/6+C0/3)*valid
  Tall=Tshape+psi*S+dev(sym(outer(wt,w)))+I*ugradpsi/2+(alpha+b)*dev(outer(w,w))
  tau=trace(Tall);MT=inv(dual(Tall));devwork=-float(np.mean(frob(Hdev,Tall)));iso=float(np.mean(q*tau))/3
  row.update(Dp_half_direct=Dp_half_direct,Dp_half_tangent=Dp_half_tangent,tangent_source=tangent_source,tangent_receiver=tangent_receiver,Dp_tangent_error=Dp_half_tangent-Dp_half_direct,alpha=alpha,b=b,Dp=float(np.mean(q*psi)),T_all_work=-float(np.mean(frob(H,Tall))),
    trace_work=iso,dev_work=devwork,dual_work=float(np.mean(q*MT)),q_T_alignment=float(np.mean(q*MT))/np.sqrt(q2*float(np.mean(MT**2))) if q2>0 and np.mean(MT**2)>0 else None,
    dev_projection_fraction=(1.5*float(np.mean(MT**2)))/float(np.mean(frob(dev(Tall),dev(Tall)))),
    work_split_error=-float(np.mean(frob(H,Tall)))-iso-devwork)
  rows.append(row);(out/'results.json').write_text(json.dumps(rows,indent=2)+'\n')
  print(name,fname,'fraction',row['fraction'],'errors',row['projection_L2'],row['null_projection_L2'],row['P_error'],'T_all',row['T_all_work'],'trace',iso,'dev',devwork,'dual',row['dual_work'],flush=True)
  del A,S,H,Hdev,B,Tall,Tshape,C0,P,h,oh,u,w,S_w,r,wt,conv,div,rhs
