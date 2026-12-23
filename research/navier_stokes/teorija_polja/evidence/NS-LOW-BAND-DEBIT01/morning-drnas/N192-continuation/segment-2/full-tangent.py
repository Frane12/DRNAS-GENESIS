"""Instantaneous full NS scalar tangent of the preserved bandlimited endpoint.
No integration. Cubic products exact quadrature when n>3K, FP64 evaluations."""
import sys,json,numpy as np
from scipy import fft
from pathlib import Path
from csv import DictReader
root=Path(sys.argv[1])
with np.load(root/'lane/latest-anchor.npz') as ck:
 h=ck['h'];n=int(ck['n']);m=int(ck['m']);nu=float(ck['nu']);t=float(ck['t'])
k0=fft.fftfreq(n)*n*m;kz=fft.rfftfreq(n)*n*m
k=[k0[:,None,None],k0[None,:,None],kz[None,None,:]];k2=sum(a*a for a in k)
def inv(a):return fft.irfftn(a,s=(n,n,n),workers=4)
wh=[1j*(k[(i+1)%3]*h[(i+2)%3]-k[(i+2)%3]*h[(i+1)%3]) for i in range(3)]
w=np.stack([inv(a) for a in wh])
S=np.empty((3,3,n,n,n))
for i in range(3):
 for j in range(i+1):
  S[i,j]=inv(.5j*(k[j]*h[i]+k[i]*h[j]));S[j,i]=S[i,j]
dw=np.stack([np.stack([inv(1j*kk*wh[i]) for i in range(3)]) for kk in k])
X=sum(np.mean(np.einsum('i...,ij...,j...->...',dw[j],S,dw[j])) for j in range(3))
I=sum(np.mean(S[j,l]*np.einsum('i...,i...->...',dw[j],dw[l])) for j in range(3) for l in range(3))
Y=0.
for j in range(3):
 for i in range(3):
  for l in range(3):
   Y+=np.mean(dw[j,i]*w[l]*inv(-.5*k[j]*(k[l]*h[i]+k[i]*h[l])))
L=sum(np.mean(inv(-k2*wh[i])**2) for i in range(3))
with open(root/'lane/signed.csv') as f:r=list(DictReader(f))[-1]
E,Z,P,D,stretch,pressure=[float(r[v]) for v in ('E','Z','P','D','stretch2','pressure_P')]
H=P-D;R=P/D;G=P**4/(Z**2*D**3);Q=H/Z**2
pv=-2*nu*X-4*nu*Y; pp=stretch+pressure+pv; dp=2*nu*(X+Y-I)-2*nu**2*L
lg=4*pp/P-2*H/Z-3*dp/D; rp=(pp-R*dp)/D; qp=(pp-dp)/Z**2-2*Z*Q**2
jrate=Z*Q**2;jrateprime=H*Q**2+2*Z*Q*qp
out=dict(t=t,E=E,Z=Z,P=P,D=D,H=H,R=R,G=G,Q=Q,X=float(X),Y=float(Y),I=float(I),L=float(L),Pvisc=float(pv),P_prime=float(pp),D_prime=float(dp),logG_prime=float(lg),R_prime=float(rp),Q_prime=float(qp),Jplus_rate=jrate,Jplus_rate_prime=float(jrateprime))
print(json.dumps(out,indent=2))
