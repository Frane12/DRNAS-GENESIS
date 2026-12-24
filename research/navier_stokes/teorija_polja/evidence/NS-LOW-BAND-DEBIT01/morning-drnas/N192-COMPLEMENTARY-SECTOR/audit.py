"""Full nonlinear NS tangent on verified bandlimited N192 anchors; no time integration.
Optional 'projected' tangent masks quadratic RHS to the original Galerkin band.
One-sided regularization of q>lambda; derivatives sampled, not interval certificates.
"""
import numpy as np
from scipy import fft
import json,sys,hashlib
from pathlib import Path
src=Path(sys.argv[1]); sha=sys.argv[2]; N=int(sys.argv[3])
mode=sys.argv[4] if len(sys.argv)>4 else 'full'; assert mode in ('full','projected')
assert hashlib.file_digest(src.open('rb'),'sha256').hexdigest()==sha
with np.load(src,allow_pickle=False) as ck:
    h=ck['h']; n=int(ck['n']); t=float(ck['t']); nu=float(ck['nu'])
K=63; assert n==192 and N>4*K and N%2==0 and nu==.00265
k=fft.fftfreq(n)*n; z=fft.rfftfreq(n)*n
ks=[k[:,None,None],k[None,:,None],z[None,None,:]]
k2=sum(x*x for x in ks)
assert not np.any(h[:,~((abs(ks[0])<=K)&(abs(ks[1])<=K)&(abs(ks[2])<=K))])
kp=fft.fftfreq(N)*N; zp=fft.rfftfreq(N)*N
pks=[kp[:,None,None],kp[None,:,None],zp[None,None,:]]; p2=sum(x*x for x in pks)
def inv(a): return fft.irfftn(a,s=(N,N,N),workers=2)
def embed(q):
    p=np.zeros((N,N,N//2+1),complex)
    for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
        for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
            p[X,Y,:K+1]=q[x,y,:K+1]*(N/n)**3
    return p
def real(q):return inv(embed(q))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
def norm(a):return float(np.mean(dot(a,a)))
def mean(x):return float(np.mean(x))
def curlh(i):return 1j*(ks[(i+1)%3]*h[(i+2)%3]-ks[(i+2)%3]*h[(i+1)%3])
def adv(i,coef,vel):
    out=np.zeros((N,N,N))
    for j in range(3):out+=vel[j]*real(1j*ks[j]*coef)
    return out
u=[real(h[i]) for i in range(3)]
om=[real(curlh(i)) for i in range(3)]
c=[real(k2*h[i]) for i in range(3)]
E=norm(u)/2; Z=norm(om)/2; D=nu*norm(c); mu=Z/E
L=cross(u,om); P=mean(dot(L,c)); H=P-D; d0=2*nu*Z*Z/E
w=[c[i]-mu*u[i] for i in range(3)]; mudot=H/E+2*nu*Z**2/E**2
dens=dot(L,w)-nu*dot(w,w)
assert abs(mean(dens)-d0-H)<1e-10
# Full, untruncated quadratic Lamb transform, projected only for pressure.
lh=[fft.rfftn(a,workers=2) for a in L]
kl=sum(pks[i]*lh[i] for i in range(3))
kl=np.divide(kl,p2,out=kl,where=p2!=0); kl[0,0,0]=0
if mode=='projected':mask=(abs(pks[0])<=K)&(abs(pks[1])<=K)&(abs(pks[2])<=K)
ut=[]; ct=[]; ot=[]
for i in range(3):
    a=lh[i]-pks[i]*kl
    if mode=='projected':a*=mask
    a-=nu*embed(k2*h[i]);ut.append(a)
del lh,kl
# Eulerian NS derivative plus advection on same initial field
du=[inv(ut[i])+adv(i,h[i],u) for i in range(3)]
# Stream physical stretching and heat; compare independent Eulerian derivative.
r2=dot(om,om); uomega=dot(u,om)
alpha=np.divide(uomega,r2,out=np.zeros_like(r2),where=r2>0)
q_p=np.zeros_like(r2);q_geo=np.zeros_like(r2);q_visc=np.zeros_like(r2)
dom=[]; omega_residual=0.
for i in range(3):
    Bi=adv(i,h[i],om); heat=real(-nu*k2*curlh(i))
    oi=inv(1j*(pks[(i+1)%3]*ut[(i+2)%3]-pks[(i+2)%3]*ut[(i+1)%3]))+adv(i,curlh(i),u)
    dom.append(oi)
    omega_residual+=mean((oi-Bi-heat)**2)
    vp=u[i]-alpha*om[i]
    q_p+=2*vp*(du[i]+nu*c[i])/Z
    q_geo-=2*alpha*vp*Bi/Z
    q_visc+=2*(-nu*vp*c[i]-alpha*vp*heat)/Z
    del Bi,heat,oi,vp
omega_residual=omega_residual**.5
del alpha,uomega
# Streaming derivatives: no simultaneous dc, dw, cross-product or vperp vectors.
dh=np.zeros((N,N,N)); LdL=np.zeros_like(dh)
for i in range(3):
    wd=inv(p2*ut[i])+adv(i,k2*h[i],u)-mudot*u[i]-mu*du[i]
    dh+=(L[i]-2*nu*w[i])*wd
    del wd
    j=(i+1)%3; l=(i+2)%3
    Ldot=du[j]*om[l]-du[l]*om[j]+u[j]*dom[l]-u[l]*dom[j]
    dh+=w[i]*Ldot
    LdL+=L[i]*Ldot
    del Ldot
del ut,w
l2=dot(L,L)
q=np.divide(l2,Z*r2,out=np.zeros_like(r2),where=r2>0)
omdom=dot(om,dom)
dchi=2*LdL-H*r2-2*Z*omdom
chi=l2-Z*r2
qdot=np.divide(2*LdL-q*(H*r2+2*Z*omdom),Z*r2,out=np.zeros_like(r2),where=r2>0)
del LdL,omdom,l2,L,dom,u,om,du,c
q_norm=-q*H/Z
q_def=qdot-(q_p+q_geo+q_visc+q_norm)
# storage F=∫χ+ / Z²: no sharp boundary term, since χ vanishes there.
M=q>1
F=mean(np.maximum(chi,0))/Z**2
Fdot=mean(np.where(M,dchi,0))/Z**2-2*H/Z*F
H_B=mean(np.where(M,dens,0))
actions=dict(H_B=H_B,H_B_minus_d0=H_B-d0,JB_rate=max(H_B,0)**2/Z**3,JC_rate=max(H_B-d0,0)**2/Z**3)
# smooth gate S(q) positive-side only, cubic 3x²-2x³
layers=[]
for eps in (.2,.1,.05,.025,.0125):
    x=np.clip((q-1)/eps,0,1)
    S=x*x*(3-2*x); Sp=np.where((x>0)&(x<1),6*x*(1-x)/eps,0)
    hb=mean(S*dens); interior=mean(S*dh)
    bflux={name:mean(dens*Sp*v) for name,v in [('pressure' if mode=='full' else 'pressure_plus_galerkin_accel_defect',q_p),('geometry',q_geo),('viscosity',q_visc),('normalizer',q_norm),('projection_defect',q_def)]}
    flux=mean(dens*Sp*qdot)
    crossing=dict(positive_enter=mean(np.maximum(dens,0)*Sp*np.maximum(qdot,0)),positive_exit=-mean(np.maximum(dens,0)*Sp*np.maximum(-qdot,0)),negative_enter=-mean(np.maximum(-dens,0)*Sp*np.maximum(qdot,0)),negative_exit=mean(np.maximum(-dens,0)*Sp*np.maximum(-qdot,0)))
    layers.append(dict(eps=eps,layer_count=int(np.sum(Sp>0)),H_B=hb,interior=interior,flux=flux,components=bflux,crossing=crossing,flux_defect=flux-sum(bflux.values()),H_Bprime=interior+flux,volume=mean(S)))
# exact d0 derivative
dd0=d0*(2*H/Z+2*nu*Z/E)
print(json.dumps(dict(t=t,N=N,mode=mode,sha=sha,E=E,Z=Z,P=P,D=D,H=H,d0=d0,d0prime=dd0,omega_material_L2_residual=omega_residual,qdot_defect_mask_L2=float(np.mean(np.where((q>.8)&(q<1.3),q_def*q_def,0))**.5),B_volume=mean(M),F=F,Fprime=Fdot,**actions,layers=layers),indent=2))
