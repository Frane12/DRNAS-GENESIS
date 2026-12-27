"""Decompose S_B on the actual endpoint B into old heat-evolved field,
recent nonlinear impulse and signed interference; all paired with actual omega.
Sampled sharp mask, no new time integration. Two padding grids."""
import numpy as np
from scipy import fft
from pathlib import Path
import hashlib,json,sys
N=int(sys.argv[1]); K=63; n=192; assert N>4*K
base=Path('../lamb-audit')
sources=[('t2.npz','900f29f31a9d04c8870c93ac11af33fa2cbadc911286b9ddce2d437bc90af426'),('t24.npz','4788f923d6919c396ccab4c4332f10624125bda9c0e8cdbaf92b196d5b876ae3'),('t28.npz','c5e15a3e02652813351771ee3e4b97658879764c10cf2cde9d59a45b9ec75bf8')]
k=fft.fftfreq(n)*n; z=fft.rfftfreq(n)*n
ks=[k[:,None,None],k[None,:,None],z[None,None,:]];k2=sum(x*x for x in ks)
def read(i):
 name,sha=sources[i];p=base/name;assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==sha
 with np.load(p,allow_pickle=False) as ck:return ck['h'],float(ck['t']),float(ck['nu'])
def real(q):
 p=np.zeros((N,N,N//2+1),complex)
 for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
  for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
   p[X,Y,:K+1]=q[x,y,:K+1]*(N/n)**3
 return fft.irfftn(p,s=(N,N,N),workers=2)
def curl(h,i):return 1j*(ks[(i+1)%3]*h[(i+2)%3]-ks[(i+2)%3]*h[(i+1)%3])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
def mean(x):return float(np.mean(x))
def pair(i,j):
 old,t,nu=read(i); h,s,_=read(j); tau=s-t
 factor=np.exp(-nu*tau*k2)
 u=[real(h[i]) for i in range(3)]; a=[real(old[i]*factor) for i in range(3)]; b=[u[i]-a[i] for i in range(3)]
 om=[real(curl(h,i)) for i in range(3)]; r2=dot(om,om);Z=mean(r2)/2
 l=cross(u,om); l2=dot(l,l); mask=l2>Z*r2
 S=mean(np.where(mask,l2-Z*r2,0))/(Z**2)
 A=cross(a,om); B=cross(b,om)
 A2=dot(A,A); B2=dot(B,B); AB=dot(A,B)
 Aterm=mean(np.where(mask,A2-Z*r2,0))/Z**2
 Bterm=mean(np.where(mask,B2,0))/Z**2
 Xterm=mean(np.where(mask,2*AB,0))/Z**2
 assert abs(S-(Aterm+Bterm+Xterm))<1e-12
 del A2,B2,AB,l2,b
 # signed H_B decomposition uses the same w from the original ledger
 E=mean(dot(u,u))/2; mu=Z/E
 w=[real(k2*h[i])-mu*u[i] for i in range(3)]
 H_a=mean(np.where(mask,dot(A,w),0)); H_b=mean(np.where(mask,dot(B,w),0)); H_diff=-nu*mean(np.where(mask,dot(w,w),0))
 H=mean(np.where(mask,dot(l,w)-nu*dot(w,w),0))
 assert abs(H-H_a-H_b-H_diff)<1e-10
 zb=.5*sum(mean(real(curl(h,i)-factor*curl(old,i))**2) for i in range(3))
 D=nu*sum(mean(real(k2*h[i])**2) for i in range(3))
 return dict(start=t,end=s,N=N,energy=E,Z=Z,S_B=S,historical=Aterm,recent=Bterm,interference=Xterm,stock_balance_defect=S-Aterm-Bterm-Xterm,H_B=H,H_historical=H_a,H_recent=H_b,H_viscous=H_diff,H_balance_defect=H-H_a-H_b-H_diff,volume_B=mean(mask),Z_recent=zb,recent_spectral_product=zb*D/(nu*Z**2),heat_velocity_max=float(np.sqrt(np.max(dot(a,a)))),history_threshold=Z/2)
pairs=[(0,1),(1,2),(0,2)] if len(sys.argv)<4 else [(int(sys.argv[2]),int(sys.argv[3]))]
print(json.dumps([pair(i,j) for i,j in pairs],indent=2))
