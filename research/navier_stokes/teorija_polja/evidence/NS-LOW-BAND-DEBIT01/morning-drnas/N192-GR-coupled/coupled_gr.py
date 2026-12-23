"""Re-analyze the preserved N192 primary trajectory; no time integration."""
import json, csv, sys
import numpy as np
from scipy import fft
from pathlib import Path
root=Path(sys.argv[1])
r=np.genfromtxt(root/'global.csv',names=True,delimiter=',',dtype=None,encoding=None)
r=r[r['eligible']]
t,E,Z,P,D,H,R=(r[k] for k in ('t','E','Z','P','D','H','R'))
G=np.maximum(P,0)**4/(Z**2*D**3)
Q=H/Z**2
weight=np.where(R>1,(R-1)/R**4,0)
j=np.maximum(H,0)**2/Z**3
v=G**2*Z
def integ(a):return float(np.trapezoid(a,t))
i,jj=np.argmax(G),np.argmax(Q)
print(json.dumps(dict(samples=len(t),G_peak=[float(t[i]),float(G[i])],Q_peak=[float(t[jj]),float(Q[jj])],G2Z=integ(v),Jplus=integ(j),energy_clock=integ(Z),identity_error=float(np.max(np.abs(np.maximum(Q,0)-G*weight))),G2Z_after_peak=float(np.trapezoid(v[i:],t[i:])),Jplus_after_peak=float(np.trapezoid(j[i:],t[i:])),G2Z_at_final=float(v[-1]),J_rate_final=float(j[-1]))))
with open(root.parent/'coupled-gr-samples.csv','w') as f:
 w=csv.writer(f);w.writerow(['t','E','Z','P','D','H','R','G','Q','weight','G2Z','Jplus_rate']);w.writerows(zip(t,E,Z,P,D,H,R,G,Q,weight,v,j))
# Exact cubic/quartic spatial quadratures in the bandlimited polynomial (floating point evaluation).
with np.load(root/(sys.argv[2] if len(sys.argv)>2 else 'latest-anchor.npz')) as ck:
 h=ck['h'];n=int(ck['n']);m=int(ck['m']); tt=float(ck['t'])
K=n//3-1; a=4*K+2
q=np.zeros((3,a,a,a//2+1),complex)
for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(a-K,a))]:
 for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(a-K,a))]:
  q[:,X,Y,:K+1]=h[:,x,y,:K+1]*(a/n)**3
del h
ks=[fft.fftfreq(a)*a*m,fft.fftfreq(a)*a*m,fft.rfftfreq(a)*a*m]
k=[ks[0][:,None,None],ks[1][None,:,None],ks[2][None,None,:]]
def inv(x):return fft.irfftn(x,s=(a,a,a),workers=4)
w=[inv(1j*(k[(i+1)%3]*q[(i+2)%3]-k[(i+2)%3]*q[(i+1)%3])) for i in range(3)]
r2=sum(ww*ww for ww in w)
s2=np.zeros_like(r2)
for i in range(3):
 s2+=inv(1j*k[i]*q[i])**2
 for j0 in range(i):
  s2+=.5*inv(1j*(k[i]*q[j0]+k[j0]*q[i]))**2
v4=float(np.mean(r2*r2)); vs=float(np.mean(r2*s2)); iso=(vs-.5*v4)/3
# Poisson: -Delta p=|S|²-|omega|²/2, so p_hat=(|S|²-|omega|²/2)_hat / |k|².
p=fft.rfftn(s2-.5*r2,workers=4); k2=sum(kk*kk for kk in k);k2[0,0,0]=1;p/=k2;p[0,0,0]=0
pressure=0.
for i in range(3):
 for jj0 in range(i+1):
  pressure-=(1 if jj0==i else 2)*float(np.mean(w[i]*w[jj0]*inv(-k[i]*k[jj0]*p)))
print(json.dumps(dict(t=tt,grid=a,Z=float(.5*np.mean(r2)),V=v4,omega2S2=vs,pressure_iso=iso,pressure_deviatoric=pressure-iso,pressure_total=pressure,prior_total=(-6.417559816248979 if len(sys.argv)>2 else -7.509071060858055),defect=pressure-(-6.417559816248979 if len(sys.argv)>2 else -7.509071060858055)),sort_keys=True))

