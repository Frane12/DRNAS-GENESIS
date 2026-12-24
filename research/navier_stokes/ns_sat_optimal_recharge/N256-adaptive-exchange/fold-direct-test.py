import numpy as np
from scipy import fft
N,K,m=8,3,14
k=np.fft.fftfreq(m,1/m).round();kz=np.fft.rfftfreq(m,1/m).round()
ph=fft.rfftn(np.random.default_rng(42).normal(size=(m,m,m)),norm='forward')
ph[(abs(k[:,None,None])>2*K)|(abs(k[None,:,None])>2*K)|(kz[None,None,:]>2*K)]=0
blocks=[np.arange(0,2*K+1),np.arange(m-2*K,m)]
for i in range(3):
 q=np.zeros((N,N,N//2+1),complex)
 for ix in blocks:
  for iy in blocks:
   x=k[ix].astype(int);y=k[iy].astype(int)
   for iz,kind in [(np.arange(0,N//2+1),'positive'),(np.arange(N//2,2*K+1),'reflected')]:
    p=ph[np.ix_(ix,iy,iz)]
    kk=[x[:,None,None],y[None,:,None],iz[None,None,:]][i];p*=1j*kk
    if kind=='positive':q[np.ix_(x%N,y%N,iz)]+=p
    else:q[np.ix_((-x)%N,(-y)%N,N-iz)]+=p.conj()
    del p
 f=fft.irfftn(q,s=(N,N,N),norm='forward')
 full=fft.fftn(fft.irfftn(ph,s=(m,m,m),norm='forward'),norm='forward')
 full*=1j*[k[:,None,None],k[None,:,None],k[None,None,:]][i]
 a=np.exp(2j*np.pi*np.arange(N)[:,None]*k[None,:]/N)
 ref=np.einsum('ax,by,cz,xyz->abc',a,a,a,full,optimize=True)
 print(i,float(np.max(abs(f-ref))))
