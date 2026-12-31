#!/usr/bin/env python3
"""Full NS tangent at actual archived solenoidal Fourier fields, not time stepping."""
import numpy as np,csv,re,json,hashlib,sys
from pathlib import Path
out=Path(__file__).parent
sets=[(Path('physics_singular_stress/adversarial'),['n80half','n96']),
      (Path('shift-feedback'),['shear64','turns/tg48'])]
def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def ip(a,b):return float(np.mean(np.sum(a*b,axis=0)))
def norm(a):return ip(a,a)
def mv(A,v):return np.einsum('ij...,j...->i...',A,v)
def dot(a,b):return np.sum(a*b,axis=0)
def outer(a,b):return a[:,None]*b[None,:]
def frob(A,B):return np.sum(A*B,axis=(0,1))
def sym(A):return (A+A.swapaxes(0,1))*.5
def proj(v,c):return v-c*dot(c,v)
def perp(A,c):return A-outer(c,mv(A.swapaxes(0,1),c))-outer(mv(A,c),c)+outer(c,c)*dot(c,mv(A,c))
rows=json.loads((out/'results.json').read_text()) if (out/'results.json').exists() else []
seen={(r['path'],r['file']) for r in rows}
for root,paths in sets:
 for name in paths:
  p=root/name;pm=dict(re.findall(r'^(N|K|nu)=(.+)$',(p/'parameters.txt').read_text(),re.M));Kcut=int(pm['K']);nu=float(pm['nu']);n=6*Kcut+2 if Kcut<=26 else 2*(5*Kcut//2+2)
  kz,ky,kx=np.meshgrid(np.fft.fftfreq(n,1/n),np.fft.fftfreq(n,1/n),np.fft.rfftfreq(n,1/n),indexing='ij')
  k=[kx,ky,kz];k2=sum(z*z for z in k)
  fft=lambda x:np.fft.rfftn(x,axes=(-3,-2,-1),norm='forward')
  inv=lambda x:np.fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),norm='forward')
  grad=lambda h:np.stack([inv(1j*z*h) for z in k],axis=1)
  idx=np.arange(-Kcut,Kcut+1)%n;ix=np.arange(Kcut+1)
  for m in csv.DictReader(open(p/'fields.csv')):
   fname=m['file']
   if (name,fname) in seen:continue
   if len(sys.argv)>1 and f'{name}:{fname}' not in sys.argv[1:]:continue
   raw=np.fromfile(p/fname,dtype='<f8').reshape((2*Kcut+1,2*Kcut+1,Kcut+1,4,2))
   h=np.zeros((3,n,n,n//2+1),complex)
   h[:,idx[:,None,None],idx[None,:,None],ix[None,None,:]]=(raw[...,:3,0]+1j*raw[...,:3,1]).transpose(3,0,1,2)
   u=inv(h);A=grad(h);S=sym(A)
   q=np.sum(A*A.swapaxes(0,1),axis=(0,1));qhat=fft(q);ph=np.divide(qhat,k2,out=np.zeros_like(qhat),where=k2>0)
   oh=1j*cross(k,h);omega=inv(oh);X=norm(omega);w=omega/np.sqrt(X);wh=oh/np.sqrt(X)
   B=grad(wh);K=float(np.mean(frob(B,B)));Sw=mv(S,w);alpha=ip(w,Sw);b=alpha-nu*K;r=Sw-alpha*w
   # Direct NS RHS from complete pressure projection; no native spectral truncation.
   conv=fft(mv(A,u));div=sum(kk*conv[i] for i,kk in enumerate(k));rhs=-(conv-np.stack([kk*np.divide(div,k2,out=np.zeros_like(div),where=k2>0) for kk in k]))-nu*k2*h
   wt=inv(1j*cross(k,rhs))/np.sqrt(X);xlog=2*ip(wt,w);wt-=.5*xlog*w
   St=sym(grad(rhs));alphat=2*ip(wt,Sw)+ip(w,mv(St,w))
   Rdirect=ip(r,mv(St,w)+mv(S,wt)-alpha*wt-alphat*w)
   # Material derivatives and independent diffusion product.
   M=np.zeros_like(w);gradR2=0.
   Stmat=St.copy()
   for l in range(3):
    Sl=sym(grad(1j*k[l]*h));M+=mv(Sl,B[:,l]);Stmat+=Sl*u[l];gradR2+=norm(mv(Sl,w)+mv(S,B[:,l])-alpha*B[:,l])
   wmat=wt+mv(B,u)
   H=np.stack([np.stack([-inv(k[i]*k[j]*ph) for j in range(3)]) for i in range(3)])
   lapS=sym(grad(-k2*h));lapw=inv(-k2*wh)
   r2=norm(r);damping=-(alpha+b)*r2;pressure=-ip(r,mv(H,w));mixed=-2*nu*ip(r,M);diff=-nu*gradR2
   pred=damping+pressure+mixed+diff
   del conv,div,rhs,St,A,B,M,wt,u,omega,q,qhat,ph,oh,wh,h
   # Physical alignment frame on omega != 0; weighted checks avoid division artefacts.
   w2=dot(w,w);valid=w2>1e-18*max(1.,float(w2.max()))
   R=np.sqrt(np.where(valid,w2,1.));c=w/R;c*=valid
   a=dot(c,mv(S,c));xi=proj(mv(S,c),c)
   g=nu*proj(lapw/R,c);g*=valid
   cmat=proj(wmat/R,c);cmat*=valid
   I=np.eye(3)[:,:,None,None,None];P=I-outer(c,c)
   C=perp(S,c);C0=C+P*a/2
   acalc=dot(c,mv(Stmat,c))+2*dot(cmat,mv(S,c))
   apred=-a*a+dot(xi,xi)+2*dot(xi,g)-dot(c,mv(H,c))+nu*dot(c,mv(lapS,c))
   xidirect=proj(mv(Stmat,c)+mv(S,cmat)-a*cmat,c)
   xipress=-proj(mv(H,c),c);xivisc=mv(C,g)-a*g+nu*proj(mv(lapS,c),c);xidamp=-2*a*xi
   xipred=xidamp+xipress+xivisc
   Cdirect=perp(Stmat,c)-outer(xi,cmat)-outer(cmat,xi)+P*acalc/2
   tf=lambda A:A-P*(np.sum(np.stack([A[i,i] for i in range(3)]),axis=0)/2)
   Cp=-tf(perp(H,c));Cv=nu*tf(perp(lapS,c))-tf(outer(xi,g)+outer(g,xi))
   Cself=a*C0;Ctransfer=-3*tf(outer(xi,xi));Cpred=Cself+Ctransfer+Cp+Cv
   W=lambda z:float(np.mean(z*w2*valid))
   ve=lambda z:np.sqrt(W(dot(z,z)))
   me=lambda z:np.sqrt(W(frob(z,z)))
   hdiff=nu*dot(c,lapw)/R
   wtlog=a-b+hdiff
   row=dict(path=name,file=fname,t=float(m['t']),grid=int(pm['N']),pad=n,nu=nu,X=X,
      alpha=alpha,K=K,b=b,r2=r2,r_half_rate_direct=Rdirect,r_half_rate=pred,
      r_damping=damping,r_pressure=pressure,r_mixed_viscosity=mixed,r_diffusion=diff,
      r_error=pred-Rdirect,orth_r=ip(w,r),X_log_error=xlog-2*b,
      direction_error=ve(cmat-xi-g),a_error=np.sqrt(W((apred-acalc)**2)),xi_error=ve(xidirect-xipred),plane_error=me(Cdirect-Cpred),
      transverse=W(dot(xi,xi)),plane=W(frob(C0,C0)),excluded_weight=float(np.mean(w2*~valid)),
      transverse_half_rate=W(dot(xi,xidirect)+wtlog*dot(xi,xi)),
      transverse_intrinsic=W(-(a+b)*dot(xi,xi)),
      transverse_pressure=W(dot(xi,xipress)),transverse_viscosity=W(dot(xi,xivisc)+hdiff*dot(xi,xi)),
      plane_half_rate=W(frob(C0,Cdirect)+wtlog*frob(C0,C0)),
      plane_intrinsic=W((2*a-b)*frob(C0,C0)),plane_tilt=W(frob(C0,Ctransfer)),
      plane_pressure=W(frob(C0,Cp)),plane_viscosity=W(frob(C0,Cv)+hdiff*frob(C0,C0)),
      SHA256=hashlib.sha256((p/fname).read_bytes()).hexdigest())
   rows.append(row)
   print(name,fname,'r2',r2,'r rates',Rdirect,damping,pressure,mixed,diff,'error',row['r_error'],'frame errors',row['direction_error'],row['a_error'],row['xi_error'],row['plane_error'],flush=True)
   (out/'results.json').write_text(json.dumps(rows,indent=2)+'\n')
   del Cdirect,Cpred,C0,C,Stmat,H,lapS,P,Cself,Ctransfer,Cp,Cv,S
