"""Independent discrete L² adjoint and trace-free multiplier checks."""
import numpy as np,json
from scipy import fft
rng=np.random.default_rng(20270102)
out=[]
for n in (16,24,32):
 k=np.array(np.broadcast_arrays(np.rint(fft.fftfreq(n)*n)[:,None,None],np.rint(fft.fftfreq(n)*n)[None,:,None],np.arange(n//2+1)[None,None,:]))
 k2=(k*k).sum(axis=0);inv=np.divide(1.,k2,out=np.zeros_like(k2),where=k2!=0); mask=np.max(abs(k),axis=0)<=(n-1)//3
 def h(x):return fft.rfftn(x,axes=(-3,-2,-1))*mask
 def r(x):return fft.irfftn(x,s=(n,)*3,axes=(-3,-2,-1))
 u=h(rng.normal(size=(3,n,n,n)));u-=k*(k*u).sum(axis=0)*inv;v=r(u)
 A=np.stack([r(1j*k[i]*u) for i in range(3)],axis=1); S=(A+A.swapaxes(0,1))/2
 T=-k[:,None]*k[None,:]*inv
 g=h(rng.normal(size=(n,n,n)));p=h(rng.normal(size=(n,n,n)));g[0,0,0]=0;p[0,0,0]=0
 gr,pr=r(g),r(p);Hg=r(T*g)
 def adv(g):return h(sum(v[i]*r(1j*k[i]*g) for i in range(3)))
 B=-adv(g)-.035*k2*g;BT=adv(p)-.035*k2*p
 C=-2*h(np.sum(S*Hg,axis=(0,1)));CT=-2*np.sum(T*h(S*pr),axis=(0,1))
 def mean(x):return np.mean(x)
 lhs=mean(pr*r(B+C));rhs=mean(gr*r(BT+CT))
 dev=Hg+np.eye(3)[:,:,None,None,None]*gr/3
 ratio=mean(np.sum(dev*dev,axis=(0,1)))/mean(gr*gr)
 out.append(dict(N=n,adjoint_abs_error=abs(lhs-rhs),tracefree_norm_ratio=ratio,tracefree_ratio_error=abs(ratio-2/3)))
 assert abs(lhs-rhs)<1e-12 and abs(ratio-2/3)<1e-12
print(out);open('audit.json','w').write(json.dumps(out,indent=2))
