#!/usr/bin/env python3
"""Normalized full-continuum tangent at saved Galerkin trigonometric polynomials; no time stepping."""
import numpy as np,csv,re,json,hashlib
from pathlib import Path
out=Path(__file__).parent
sets=[(Path('physics_singular_stress/adversarial'),['n80half','n96']),
      (Path('shift-feedback'),['shear64','turns/tg48'])]
rows=[]
def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def ip(a,b):return float(np.mean(np.sum(a*b,axis=0)))
def norm(a):return ip(a,a)
for root,paths in sets:
 for name in paths:
  p=root/name;pm=dict(re.findall(r'^(N|K|nu)=(.+)$',(p/'parameters.txt').read_text(),re.M));Kcut=int(pm['K']);nu=float(pm['nu']);n=4*Kcut+2
  kz,ky,kx=np.meshgrid(np.fft.fftfreq(n,1/n),np.fft.fftfreq(n,1/n),np.fft.rfftfreq(n,1/n),indexing='ij')
  k=[kx,ky,kz];k2=sum(z*z for z in k);mask=(abs(kx)<=Kcut)&(abs(ky)<=Kcut)&(abs(kz)<=Kcut)
  fft=lambda x:np.fft.rfftn(x,axes=(-3,-2,-1),norm='forward')
  inv=lambda x:np.fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),norm='forward')
  grad=lambda h:np.stack([inv(1j*z*h) for z in k],axis=1)
  idx=np.arange(-Kcut,Kcut+1)%n;ix=np.arange(Kcut+1)
  for m in csv.DictReader(open(p/'fields.csv')):
   fname=m['file']
   # Retain all initial, transition, record and warning fields for selected runs.
   raw=np.fromfile(p/fname,dtype='<f8').reshape((2*Kcut+1,2*Kcut+1,Kcut+1,4,2))
   h=np.zeros((4,n,n,n//2+1),complex)
   h[:,idx[:,None,None],idx[None,:,None],ix[None,None,:]]=(raw[...,0]+1j*raw[...,1]).transpose(3,0,1,2)
   u=inv(h[:3]);A=grad(h[:3]);S=(A+A.swapaxes(0,1))*.5
   q=np.sum(A*A.swapaxes(0,1),axis=(0,1));qhat=fft(q);ph=np.divide(qhat,k2,out=np.zeros_like(qhat),where=k2>0)
   oh=1j*cross(k,h[:3]);omega=inv(oh);X=norm(omega);w=omega/np.sqrt(X);wh=oh/np.sqrt(X)
   B=grad(wh);K=float(np.mean(np.sum(B*B,axis=(0,1))))
   Sw=np.einsum('ij...,j...->i...',S,w);alpha=ip(w,Sw)
   r=Sw-alpha*w;d=nu*inv((K-k2)*wh);s=r+d
   w2=np.sum(w*w,axis=0);wr=np.sum(w*r,axis=0)
   var=float(np.mean(np.divide(wr**2,w2,out=np.zeros_like(w2),where=w2>0)))
   transverse=norm(r)-var
   plane=float(np.mean(w2*np.sum(S*S,axis=(0,1))))-1.5*(alpha**2+var)-2*transverse
   conc=float(X*np.mean(w2*w2))

   Fpress=0.
   for i in range(3):
    for j in range(i,3):
     Fpress+=float(np.mean(w[i]*w[j]*inv(k[i]*k[j]*ph)))*(1 if i==j else 2)
   iso=float(np.mean(q*w2)/3);dev=Fpress-iso
   dualhat=np.zeros_like(qhat)
   for i in range(3):
    for j in range(i,3):
     mproj=(np.divide(k[i]*k[j],k2,out=np.zeros_like(k2),where=k2>0)-(1/3 if i==j else 0))*(k2>0)
     dualhat+=(1 if i==j else 2)*mproj*fft(w[i]*w[j])
   dual=inv(dualhat);dualm=float(np.sqrt(np.mean(dual*dual)));qnorm=float(np.sqrt(np.mean(q*q)))
   w4=float(np.sqrt(np.mean(w2*w2)))
   eta=dualm/(2*w4/3) if w4>0 else 0
   corr=dev/(qnorm*dualm) if qnorm*dualm>1e-14 else None
   dual_error=float(np.mean(q*dual))-dev

   comp=-float(np.mean(np.einsum('jk...,ij...,ik...->...',S,B,B)))
   r2=norm(r);d2=norm(d);rd=ip(r,d);s2=norm(s)
   ad=-alpha**2+s2-d2+Fpress
   kd=-2*ip(d,s)/nu+2*comp
   sumrate=-alpha**2+r2-2*d2+Fpress+2*nu*comp
   diffrate=-alpha**2+norm(r+2*d)-2*d2+Fpress-2*nu*comp
   rel=None;relDirect=None
   if alpha>1e-13*max(1.,np.sqrt(r2)):
    R=alpha/(nu*K)
    rel=-alpha+norm(r+(1+R)*d)/alpha-(1+R**2)*d2/alpha+Fpress/alpha-2*comp/K
    relDirect=ad/alpha-kd/K
   conv=fft(np.einsum('j...,ij...->i...',u,A))
   div=sum(kk*conv[i] for i,kk in enumerate(k));rhs=-(conv-np.stack([kk*np.divide(div,k2,out=np.zeros_like(div),where=k2>0) for kk in k]))-nu*k2*h[:3]
   def derivatives(f):
    oht=1j*cross(k,f);wt=inv(oht)/np.sqrt(X)
    xlog=2*ip(w,wt)
    At=grad(f)
    pd=2*ip(wt,Sw)+float(np.mean(np.einsum('i...,ij...,j...->...',w,At,w)))
    kt=2*float(np.mean(np.sum(B*grad(oht/np.sqrt(X)),axis=(0,1))))-K*xlog
    return pd-alpha*xlog,kt,xlog
   aa,kk,xx=derivatives(rhs);aan,kkn,xxn=derivatives(rhs*mask)
   # Material tangent of normalized vorticity, independently from full evolution (instantaneous).
   dtw=inv(1j*cross(k,rhs))/np.sqrt(X)-.5*xx*w+np.einsum('j...,ij...->i...',u,B)
   materr=norm(dtw-s)**.5
   row=dict(path=name,file=fname,t=float(m['t']),grid=int(pm['N']),pad=n,nu=nu,X=X,
      alpha=alpha,K=K,beta=alpha-nu*K,alpha_rate=ad,K_rate=kd,sum_rate=sumrate,difference_rate=diffrate,
      shape_r2=r2,shape_d2=d2,shape_rd=rd,shape_material2=s2,var_a=var,transverse=transverse,
      pressure=Fpress,pressure_iso=iso,pressure_dev=dev,pressure_dual_norm=dualm,qnorm=qnorm,w4=w4,pressure_dual_efficiency=eta,pressure_signed_alignment=corr,pressure_dual_error=dual_error,plane_anisotropy=plane,vorticity_concentration=conc,trace_split_error=iso-(.5*(alpha**2+var)+2*transverse/3+plane/3-conc/6),sum_expanded=-.5*alpha**2+1.5*var+5*transverse/3+plane/3-conc/6+dev-2*d2+2*nu*comp,compression=comp,relative_rate=rel,relative_rate_direct_formula=relDirect,
      direct_alpha_rate=aa,direct_K_rate=kk,direct_X_log=xx,native_alpha_rate=aan,native_K_rate=kkn,native_X_log=xxn,
      native_alpha_error=aan-aa,native_K_error=kkn-kk,material_error=materr,
      orth_r=ip(w,r),orth_d=ip(w,d),sum_error=sumrate-aa-nu*kk,diff_error=diffrate-aa+nu*kk,
      alpha_error=ad-aa,K_error=kd-kk,sha256=hashlib.sha256((p/fname).read_bytes()).hexdigest())
   rows.append(row)
   print(name,fname,'t',row['t'],'a/K',alpha,K,'alpha rate',ad,'K rate',kd,'sum',sumrate,'r²/d²/rd',r2,d2,rd,'press',Fpress,'compression',comp,'relative',rel,'closure',ad-aa,kd-kk,materr,flush=True)
(out/'results.json').write_text(json.dumps(rows,indent=2)+'\n')
