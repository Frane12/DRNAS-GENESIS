"""Actual local kinetic-energy material equation and q-boundary reclassification
from the same full N192 states. No new integration; sampled smoothed masks."""
import numpy as np
from scipy import fft
import json,sys,hashlib
from pathlib import Path
src=Path(sys.argv[1]); sha=sys.argv[2]; N=int(sys.argv[3])
assert hashlib.file_digest(src.open('rb'),'sha256').hexdigest()==sha
with np.load(src,allow_pickle=False) as ck:h=ck['h'];n=int(ck['n']);t=float(ck['t']);nu=float(ck['nu'])
K=63; assert n==192 and N>4*K
k=fft.fftfreq(n)*n; z=fft.rfftfreq(n)*n; ks=[k[:,None,None],k[None,:,None],z[None,None,:]];k2=sum(x*x for x in ks)
kp=fft.fftfreq(N)*N; zp=fft.rfftfreq(N)*N; pks=[kp[:,None,None],kp[None,:,None],zp[None,None,:]]; p2=sum(x*x for x in pks)
def inv(a):return fft.irfftn(a,s=(N,N,N),workers=2)
def real(q):
 p=np.zeros((N,N,N//2+1),complex)
 for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
  for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
   p[X,Y,:K+1]=q[x,y,:K+1]*(N/n)**3
 return inv(p)
def curl(i):return 1j*(ks[(i+1)%3]*h[(i+2)%3]-ks[(i+2)%3]*h[(i+1)%3])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
def mean(x):return float(np.mean(x))
u=[real(h[i]) for i in range(3)]; om=[real(curl(i)) for i in range(3)]
L=cross(u,om); c=[real(k2*h[i]) for i in range(3)]
r2=dot(om,om); e=dot(u,u)/2; Z=mean(r2)/2; E=mean(e)
q=np.divide(dot(L,L),Z*r2,out=np.zeros_like(r2),where=r2>0)
P=mean(dot(L,c));D=nu*mean(dot(c,c));H=P-D
# Pressure from full Bernoulli gradient: Q_grad(u×ω) = ∇(p+e).
kl=np.zeros_like(p2,dtype=complex)
for j in range(3):kl+=pks[j]*fft.rfftn(L[j],workers=2)
kl=np.divide(kl,p2,out=kl,where=p2!=0);kl[0,0,0]=0
del L
B=[np.zeros_like(e) for j in range(3)]
diss=np.zeros_like(e); pressure=[np.zeros_like(e) for j in range(3)]
for j in range(3):
 ge=np.zeros_like(e)
 for i in range(3):
  v=real(1j*ks[j]*h[i]);diss+=nu*v*v;B[i]+=om[j]*v;ge+=u[i]*v
 pressure[j]=inv(pks[j]*kl)-ge
del kl
pwork=-dot(u,pressure); heat=-nu*dot(u,c); diffusion=heat+diss
assert abs(mean(pwork))<1e-10
assert abs(mean(diffusion))<1e-10
assert abs(mean(diss)-2*nu*Z)<1e-10
alpha=np.divide(dot(u,om),r2,out=np.zeros_like(r2),where=r2>0);vp=[u[i]-alpha*om[i] for i in range(3)]
q_p=-2*dot(vp,pressure)/Z; q_geo=-2*alpha*dot(vp,B)/Z
q_visc=2*(-nu*dot(vp,c)-alpha*sum(vp[i]*real(-nu*k2*curl(i)) for i in range(3)))/Z
q_norm=-q*H/Z
qdot=q_p+q_geo+q_visc+q_norm
del u,om,c,B,pressure,vp,alpha,r2
mask=q>1
report=dict(t=t,N=N,energy=E,Z=Z,H=H,volume_B=mean(mask),E_B=mean(np.where(mask,e,0)),diss_B=mean(np.where(mask,diss,0)),diss_whole=2*nu*Z,whole_defect=mean(pwork+diffusion-diss)+2*nu*Z,layers=[])
# q-smoothed local kinetic budget. Interior pressure work + diffusive flux - dissipation.
for eps in (.2,.1,.05,.025):
 x=np.clip((q-1)/eps,0,1); W=x*x*(3-2*x); Wp=np.where((x>0)&(x<1),6*x*(1-x)/eps,0)
 f={name:mean(e*Wp*v) for name,v in [('pressure',q_p),('geometry',q_geo),('viscosity',q_visc),('normalizer',q_norm)]}
 crossing=mean(e*Wp*qdot); p=mean(W*pwork); v=mean(W*diffusion); d=mean(W*diss)
 report['layers'].append(dict(eps=eps,E_B=mean(W*e),volume=mean(W),pressure_work=p,viscous_diffusion=v,dissipation=d,relative_boundary=crossing,boundary_split=f,derivative=p+v-d+crossing))
print(json.dumps(report,indent=2))
