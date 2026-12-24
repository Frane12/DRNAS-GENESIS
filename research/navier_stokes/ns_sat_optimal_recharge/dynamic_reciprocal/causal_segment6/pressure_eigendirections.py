"""Actual signed strain-eigenframe decomposition of ∫S:K² on one filtered Fourier state."""
import argparse,json
import numpy as np
from scipy import fft
from geometry_components import source,ks,proj
def run(path,cut,n):
 m,U,_=source(path,n);K=ks(m);q=sum(x*x for x in K);V=proj(U,K,q);del U
 k=ks(n);q=sum(x*x for x in k);mask=q<=cut*cut;idx=fft.fftfreq(n,1/n).astype(int)%m
 U=[x[np.ix_(idx,idx,np.minimum(np.arange(n//2+1),m//2))]*mask for x in V];del V
 iv=lambda x:fft.irfftn(x,s=(n,n,n),norm='forward',workers=2);fw=lambda x:fft.rfftn(x,norm='forward',workers=2)
 A=np.stack([np.stack([iv(1j*k[j]*U[i]) for j in range(3)]) for i in range(3)])
 Q=np.einsum('ijxyz,jixyz->xyz',A,A);S=.5*(A+A.swapaxes(0,1));del A
 den=q.copy();den[0,0,0]=1;ph=fw(Q)/den;ph[0,0,0]=0
 HP=np.stack([np.stack([iv(-k[i]*k[j]*ph) for j in range(3)]) for i in range(3)])
 signed=np.zeros(3);positive=np.zeros(3);negative=np.zeros(3);weights=np.zeros(3);direct=0.
 for i in range(0,n,4):
  s=S[:,:,i:i+4].transpose(2,3,4,0,1);h=HP[:,:,i:i+4].transpose(2,3,4,0,1)
  lam,v=np.linalg.eigh(s);w=np.sum((h@v)**2,axis=-2);c=lam*w
  signed+=np.sum(c,axis=(0,1,2));positive+=np.sum(np.maximum(c,0),axis=(0,1,2));negative+=np.sum(np.minimum(c,0),axis=(0,1,2));weights+=np.sum(w,axis=(0,1,2))
  direct+=np.sum(np.einsum('...ij,...ik,...jk->...',s,h,h))
 scale=n**3;signed/=scale;positive/=scale;negative/=scale;weights/=scale;direct/=scale
 return dict(path=path,grid=n,cut=cut,eigenvalues_sorted='increasing',signed=signed.tolist(),positive=positive.tolist(),negative=negative.tolist(),total_positive=float(positive.sum()),total_negative=float(negative.sum()),pressure_direction_weights_fraction=(weights/weights.sum()).tolist(),total=float(signed.sum()),direct=float(direct),residual=float(signed.sum()-direct),pressure_variance_source_from_tensor=float(4/3*signed.sum()))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('path');p.add_argument('--cut',type=int,default=31);p.add_argument('--grid',type=int,default=192);a=p.parse_args();print(json.dumps(run(a.path,a.cut,a.grid),indent=2))
