"""Full pressure Hessian on the same trigonometric Galerkin state; >4K zero-padded exact products.
The Eulerian pressure contribution to the continuum-style log moment jerk is split into force-induced transport and Hessian. This is not a continuous-history reconstruction.
"""
import numpy as np,sys,json
from scipy import fft
fname=sys.argv[1];out=sys.argv[2]
with open(fname,'rb') as f:
 N,n=np.fromfile(f,np.int32,2); t=np.fromfile(f,np.float64,1)[0];N=int(N);P=N//2+1; a=np.fromfile(f,np.complex128,3*N*N*P).reshape(3,N,N,P)
K=(N-1)//3;PN=fft.next_fast_len(4*K+1);ix=np.arange(-K,K+1);iz=np.arange(K+1);oi=(ix[:,None,None]%N,ix[None,:,None]%N,iz[None,None,:]);ni=(ix[:,None,None]%PN,ix[None,:,None]%PN,iz[None,None,:]);shape=(PN,)*3
fq=np.rint(fft.fftfreq(N)*N);k=np.array(np.broadcast_arrays(fq[:,None,None],fq[None,:,None],np.arange(P)[None,None,:]));q=np.sum(k*k,0);mask=np.max(abs(k),0)<=K;wtg=np.full(q.shape,2.);wtg[:,:,0]=1;wtg[:,:,-1]=1
wh=1j*np.cross(k,a,axisa=0,axisb=0,axisc=0);mass=.5*wtg*np.sum(abs(wh)**2,axis=0);Z=mass.sum();band=np.zeros(q.shape)
for b in range(1,10):band[(q>4**(b-1))&(q<=4**b)]=b
L=(mass*band).sum()/Z
def preal(z):
 zz=np.zeros((*z.shape[:-3],PN,PN,PN//2+1),complex);zz[(...,)+ni]=z[(...,)+oi]
 return fft.irfftn(zz,s=shape,axes=(-3,-2,-1),norm='forward',workers=1)
# Build q=tr(grad u)^2 on padded grid in pairs. q includes all modes ≤2K.
qg=np.zeros(shape)
for i in range(3):
 for j in range(i,3):
  aij=preal(1j*k[j]*a[i]);aji=aij if j==i else preal(1j*k[i]*a[j]);qg+=(1 if j==i else 2)*aij*aji
  del aij,aji
qh=fft.rfftn(qg,norm='forward',workers=1);del qg
s=np.rint(fft.fftfreq(PN)*PN);kk=np.array(np.broadcast_arrays(s[:,None,None],s[None,:,None],np.arange(PN//2+1)[None,None,:]));q2=np.sum(kk*kk,0);ph=np.divide(qh,q2,out=np.zeros_like(qh),where=q2>0);del qh,q2
inv=lambda h:fft.irfftn(h,s=shape,norm='forward',workers=1)
w=preal(wh);ww=preal(wh*(band-L))
transport=0.;hessian=0.
for j in range(3):
 gp=inv(1j*kk[j]*ph);gw=preal(1j*k[j]*wh);transport+=float(np.mean(np.sum(ww*gw,axis=0)*gp))/Z;del gp,gw
 for i in range(3):
  h=inv(-kk[i]*kk[j]*ph);hessian-=float(np.mean(ww[i]*w[j]*h))/Z
row=dict(t=t,N=N,pad=PN,L=L,pressure_transport=transport,pressure_Hessian=hessian,pressure_total=transport+hessian)
json.dump(row,open(out,'w'));print(row,flush=True)
