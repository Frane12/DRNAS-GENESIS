import numpy as np
import json
from math import sqrt
kappa=sqrt(2/27)
rows=[]
for n in (32,48,64):
    ax=(0,1,2)
    x=np.arange(n)*2*np.pi/n
    X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
    k=np.stack(np.meshgrid(*([np.fft.fftfreq(n,1/n)]*3),indexing='ij'),axis=-1)
    k2=np.sum(k*k,axis=-1)
    def fft(a):return np.fft.fftn(a,axes=ax)
    def inv(a):return np.fft.ifftn(a,axes=ax).real
    def grad(h):return inv(1j*h[..., :,None]*k[...,None,:])
    def sym(a):return (a+a.swapaxes(-1,-2))*.5
    def mm(a,b):return np.einsum('...ij,...jk->...ik',a,b)
    def hess_pressure(mat):
        ph=np.divide(fft(np.trace(mat,axis1=-2,axis2=-1)),k2,out=np.zeros(k2.shape,complex),where=k2>0)
        return inv(-ph[...,None,None]*k[..., :,None]*k[...,None,:])
    def project(h):
        d=np.divide(np.sum(h*k,axis=-1),k2,out=np.zeros(k2.shape,complex),where=k2>0)
        return h-d[...,None]*k
    def nonlinear(h):
        a=inv(h); g=grad(h)
        return project(fft(np.einsum('...j,...ij->...i',a,g)))
    def norm(a):return np.sqrt(np.mean(np.sum(a*a,axis=(-1,-2))))
    u0=np.stack([np.sin(X)*np.cos(Y)*np.cos(Z)+.3*np.sin(2*Y)+.17*np.sin(Z),-np.cos(X)*np.sin(Y)*np.cos(Z)+.4*np.sin(2*Z)+.13*np.cos(X),.2*np.sin(2*X)+.11*np.cos(Y)],axis=-1)
    for sign in (1,-1):
      uh=fft(sign*u0); G=grad(uh); S=sym(G); psi=kappa*np.linalg.norm(S,axis=(-1,-2));
      U=np.divide(kappa*S,psi[...,None,None],out=np.zeros_like(S),where=psi[...,None,None]>1e-14)
      full_op=sym(grad(nonlinear(uh)))
      full_mat=sym(mm(G,G))+hess_pressure(mm(G,G))
      for kin,kout in ((1.1,2.1),(1.8,3.1)):
        vh=uh*(k2<=kin**2)[...,None]; wh=uh-vh
        w=inv(wh); A=grad(vh); B=grad(wh); Sv=sym(A)
        mats=mm(A,A)+mm(A,B)+mm(B,A)
        lowmat=sym(mats)+hess_pressure(mats)
        hh_mat=sym(mm(B,B))+hess_pressure(mm(B,B))
        hhn=nonlinear(wh)
        hhlo=sym(grad(hhn*(k2<=kout**2)[...,None])); hhhi=sym(grad(hhn*(k2>kout**2)[...,None]))
        wgradSv=inv(1j*fft(Sv)[...,None]*k[...,None,None,:])
        transport=np.einsum('...m,...ijm->...ij',w,wgradSv)
        supA=np.max(np.linalg.norm(A,axis=(-1,-2))); Ytot=norm(G)**2
        for frac in (.02,.1,.25):
          L=float(np.quantile(psi,1-frac)); q=np.maximum(psi-L,0); qU=q[...,None,None]*U
          def R(a):return -kappa*np.mean(np.sum(qU*a,axis=(-1,-2)))
          total=R(full_op); low=R(lowmat); adv=R(transport); lowout=R(hhlo); hi=R(hhhi)
          # R_total = R_HH,hi + R_HH,lo + R_low,mat + R(w.grad Sv)
          sqZ=sqrt(np.mean(q*q)); bound=2*sqrt(5)*kappa*sqZ*sqrt(Ytot)*supA
          advbound=kappa*sqZ*sqrt(np.mean(np.sum(w*w,axis=-1)))*np.max(np.sqrt(np.sum(wgradSv*wgradSv,axis=(-1,-2,-3))))
          rows.append(dict(n=n,sign=sign,kin=kin,kout=kout,frac=frac,total=total,low=low,adv=adv,lowout=lowout,hi=hi,split_error=abs(total-(hi+lowout+low+adv)),material_error=abs(total-R(full_mat)),matrix_error=abs(R(full_mat)-R(lowmat)-R(hh_mat)),low_bound=bound,low_margin=bound-abs(low),adv_bound=advbound,adv_margin=advbound-abs(adv)))
print(json.dumps({'panels':len(rows),'max_split_error':max(r['split_error'] for r in rows),'max_material_error':max(r['material_error'] for r in rows),'max_matrix_error':max(r['matrix_error'] for r in rows),'min_low_margin':min(r['low_margin'] for r in rows),'min_adv_margin':min(r['adv_margin'] for r in rows),'sample':[r for r in rows if r['n']==64 and r['kin']==1.1 and r['frac']==.02]},indent=2))
