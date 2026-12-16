import numpy as np
kappa=np.sqrt(2/27); nu=.015
for N in [32,48,64]:
 x=np.arange(N)*2*np.pi/N; X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
 u=np.stack([np.sin(X)*np.cos(Y)*np.cos(Z)+.3*np.sin(2*Y),-np.cos(X)*np.sin(Y)*np.cos(Z)+.4*np.sin(2*Z),.2*np.sin(2*X)],axis=-1)
 ks=np.fft.fftfreq(N,1/N); k=np.stack(np.meshgrid(ks,ks,ks,indexing='ij'),axis=-1); K2=(k*k).sum(-1); ax=(0,1,2)
 uh=np.fft.fftn(u,axes=ax)
 G=np.fft.ifftn(1j*uh[..., :,None]*k[...,None,:],axes=ax).real
 S=(G+G.swapaxes(-1,-2))/2
 psrc=np.einsum('...ij,...ji->...',G,G); ph=np.divide(np.fft.fftn(psrc),K2,out=np.zeros(K2.shape,complex),where=K2>0)
 Hp=np.fft.ifftn(-ph[...,None,None]*k[..., :,None]*k[...,None,:],axes=ax).real
 R=-kappa**2*(np.linalg.det(G)+np.einsum('...ij,...ij->...',S,Hp))
 psi=kappa*np.linalg.norm(S,axis=(-1,-2)); b=psi.ravel(); rr=R.ravel(); idx=np.argsort(b)[::-1]; ss=b[idx]; ar=rr[idx]; F=np.cumsum(ar)/b.size
 adv=np.einsum('...j,...ij->...i',u,G); advh=np.fft.fftn(adv,axes=ax); longitudinal=np.divide((advh*k).sum(-1),K2,out=np.zeros(K2.shape,complex),where=K2>0)
 ut=-(advh-longitudinal[...,None]*k)-nu*K2[...,None]*uh
 Gt=np.fft.ifftn(1j*ut[..., :,None]*k[...,None,:],axes=ax).real; St=(Gt+Gt.swapaxes(-1,-2))/2
 psit=np.divide(kappa**2*np.einsum('...ij,...ij->...',S,St),psi,out=np.zeros_like(psi),where=psi>1e-12)
 psih=np.fft.fftn(psi); gradpsi=np.fft.ifftn(1j*psih[...,None]*k,axes=ax).real
 # orientation loss computed by derivative chain of S, avoiding differentiating singular normalized S
 gS=np.fft.ifftn(1j*np.fft.fftn(S,axes=ax)[...,None]*k[...,None,None,:],axes=ax).real
 gnorm=np.divide(kappa**2*np.einsum('...ij,...ijm->...m',S,gS),psi[...,None],out=np.zeros_like(gradpsi),where=psi[...,None]>1e-12)
 ori=np.maximum(0,kappa**2*np.sum(gS*gS,axis=(-1,-2,-3))-np.sum(gnorm*gnorm,axis=-1))
 beta=np.divide(-2*kappa*np.linalg.det(S),np.linalg.norm(S,axis=(-1,-2)),out=np.zeros_like(psi),where=psi>1e-12)
 print('N',N,'mean_R',R.mean(),'psi_max',psi.max())
 for frac in [.02,.1,.25]:
  L=np.quantile(b,1-frac); q=np.maximum(psi-L,0); mask=ss>L; n=mask.sum(); st=ss[:n]; lows=np.r_[st[1:],L]; Fsub=F[:n]
  flux_integral=np.sum(Fsub*L*(1/lows-1/st))
  direct=np.mean(np.divide(q*R,psi,out=np.zeros_like(psi),where=psi>0))
  # direct full pointwise projected NS production, subtract advection and exact local tensor viscosity before comparison
  DS=np.fft.ifftn(-K2[...,None,None]*np.fft.fftn(S,axes=ax),axes=ax).real
  Dpsi=np.divide(kappa**2*np.einsum('...ij,...ij->...',S,DS),psi,out=np.zeros_like(psi),where=psi>1e-12)
  lhs=np.mean(q*(psit+np.einsum('...i,...i->...',u,gnorm)-nu*Dpsi))
  rhs=np.mean(q*beta)+flux_integral
  phi=F[n-1] if n else 0.0
  tv=np.sum(ar[:n]/st)/b.size
  tv_from=(phi-flux_integral)/L
  print('frac',frac,'L',L,'direct',direct,'weighted',flux_integral,'err',abs(direct-flux_integral),'prod_err',abs(lhs-rhs),'T_v',tv,'T_v_error',abs(tv-tv_from),'Phi',phi,'reverse',-flux_integral)
