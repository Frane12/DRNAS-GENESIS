"""Recompute exact polynomial spatial balances at the archived N192 anchors;
float64, 254^3 padding (>4*63), no time integration."""
import sys, hashlib, json
from pathlib import Path
import numpy as np
from scipy import fft
K=63
N=int(sys.argv[3]) if len(sys.argv)>3 else 254
assert N%2==0 and N>4*K
a=Path(sys.argv[1])
expected=sys.argv[2]
assert hashlib.file_digest(a.open('rb'),'sha256').hexdigest()==expected
with np.load(a,allow_pickle=False) as ck:
    h=ck['h']; n=int(ck['n']); t=float(ck['t']); nu=float(ck['nu'])
assert n==192 and nu==.00265
k=fft.fftfreq(n)*n; z=fft.rfftfreq(n)*n
kx=k[:,None,None]; ky=k[None,:,None]; kz=z[None,None,:]
ks=[kx,ky,kz]; k2=kx*kx+ky*ky+kz*kz
mask=(abs(kx)<=K)&(abs(ky)<=K)&(abs(kz)<=K)
assert not np.any(h[:,~mask])
def embed(q):
    p=np.zeros((N,N,N//2+1),complex)
    for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
        for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
            p[X,Y,:K+1]=q[x,y,:K+1]*(N/n)**3
    return fft.irfftn(p,s=(N,N,N),workers=2)
def curlh(i):
    j=(i+1)%3; l=(i+2)%3
    return 1j*(ks[j]*h[l]-ks[l]*h[j])
def norm2(a):
    return float(sum(np.mean(x*x) for x in a))
def dot(a,b):
    return float(sum(np.mean(x*y) for x,y in zip(a,b)))
u=[embed(h[i]) for i in range(3)]
om=[embed(curlh(i)) for i in range(3)]
c=[embed(k2*h[i]) for i in range(3)]
E=norm2(u)/2; Z=norm2(om)/2; D=nu*norm2(c)
L=[u[(i+1)%3]*om[(i+2)%3]-u[(i+2)%3]*om[(i+1)%3] for i in range(3)]
P=dot(L,c)
mu=Z/E
w=[c[i]-mu*u[i] for i in range(3)]
Lam=norm2(L); C=norm2(w); H=P-D
projection0=2*nu*Z*Z/E
mismatch=nu*norm2([w[i]-L[i]/(2*nu) for i in range(3)])
assert abs(P-dot(w,L))<1e-10
assert abs(C-(D/nu-2*Z*Z/E))<1e-9
assert abs(H-(Lam/(4*nu)-projection0-mismatch))<1e-9
# Helmholtz projection of exact quadratic Lamb vector (support +/- 126).
q=fft.fftfreq(N)*N;r=fft.rfftfreq(N)*N
pks=[q[:,None,None],q[None,:,None],r[None,None,:]]
p2=sum(x*x for x in pks)
kk=sum(pks[i]*fft.rfftn(L[i],workers=2) for i in range(3))
weight=np.where((r==0)|(r==N/2),1,2)
gradient=np.sum(np.divide(abs(kk)**2,p2,out=np.zeros_like(p2),where=p2!=0)*weight)/N**6
sol=Lam-gradient
mismatch_sol=mismatch-gradient/(4*nu)
Gamma=E*sol/(8*nu**2*Z**2); s=E*D/(2*nu*Z**2)
assert (P/D)**2 <= 4*Gamma*(s-1)/s**2+1e-10
assert abs(H-(sol/(4*nu)-projection0-mismatch_sol))<1e-9
# grid-sampled amplitude partition, not polynomial/certified quadrature.
r2=sum(x*x for x in om); l2=sum(x*x for x in L); Lw=sum(x*y for x,y in zip(L,w)); w2=sum(x*x for x in w)
part=[]
for lam in (0.25,0.5,1.,2.,4.):
    low=l2<=lam*Z*r2
    P_lo=float(np.mean(np.where(low,Lw,0.)))
    H_lo=float(np.mean(np.where(low,Lw-nu*w2,0.)))
    part.append(dict(lambda_=lam,grid_fraction=float(low.mean()),P_lo=P_lo,H_lo=H_lo,G_lo=max(P_lo,0.)**4/(Z**2*D**3)))
print(json.dumps(dict(t=t,source_sha256=expected,E=E,Z=Z,P=P,D=D,H=H,R=P/D,G=max(P,0)**4/(Z**2*D**3),s=s,Lambda=Lam,Lambda_sol=sol,Lambda_gradient=float(gradient),gradient_fraction=float(gradient/Lam),Gamma_sol=Gamma,baseline=projection0,mismatch=mismatch,mismatch_sol=float(mismatch_sol),balance_defect=float(H-(sol/(4*nu)-projection0-mismatch_sol)),P_dot_defect=P-dot(w,L),C=C,parts=part),indent=2))
