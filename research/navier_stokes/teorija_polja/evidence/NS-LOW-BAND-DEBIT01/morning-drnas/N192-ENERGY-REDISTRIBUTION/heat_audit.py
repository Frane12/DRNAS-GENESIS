"""Existing N192 anchors only: exact Fourier energy transfer of bandlimited state
and actual-versus-heat causal endpoint differences. No new integration."""
import hashlib, json
from pathlib import Path
import numpy as np
from scipy import fft
base=Path('../lamb-audit')
sources=[
('t2.npz','900f29f31a9d04c8870c93ac11af33fa2cbadc911286b9ddce2d437bc90af426'),
('t24.npz','4788f923d6919c396ccab4c4332f10624125bda9c0e8cdbaf92b196d5b876ae3'),
('t28.npz','c5e15a3e02652813351771ee3e4b97658879764c10cf2cde9d59a45b9ec75bf8')]
K=63
def read(name,expected):
    p=base/name
    assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==expected
    with np.load(p,allow_pickle=False) as f:
        h=f['h'];n=int(f['n']);t=float(f['t']);nu=float(f['nu'])
    assert n==192 and nu==.00265 and n>3*K
    return h,t,nu
n=192;k=fft.fftfreq(n)*n;z=fft.rfftfreq(n)*n
kvec=[k[:,None,None],k[None,:,None],z[None,None,:]]
k2=sum(x*x for x in kvec); r=np.sqrt(k2)
mask=(abs(kvec[0])<=K)&(abs(kvec[1])<=K)&(abs(kvec[2])<=K)
weight=np.where((z==0)|(z==n/2),1.,2.)/n**6
def ip(h,g,m=0):
    return float(np.sum(np.real(np.sum(h.conj()*g,axis=0))*weight*k2**m))
def e_spec(h):
    return .5*np.sum(abs(h)**2,axis=0)*weight
def mom(e):return [float(np.sum(e*k2**j)) for j in (0,1,2)]
def state(h,t,nu):
    assert not np.any(h[:,~mask])
    div=sum(kvec[i]*h[i] for i in range(3))
    assert np.linalg.norm(div)/np.linalg.norm(h)<1e-10
    e=e_spec(h); E,Z,m2=mom(e); D=2*nu*m2
    u=[fft.irfftn(h[i],s=(n,n,n),workers=2) for i in range(3)]
    om=[fft.irfftn(1j*(kvec[(i+1)%3]*h[(i+2)%3]-kvec[(i+2)%3]*h[(i+1)%3]),s=(n,n,n),workers=2) for i in range(3)]
    T=np.zeros_like(e)
    for i in range(3):
        L=u[(i+1)%3]*om[(i+2)%3]-u[(i+2)%3]*om[(i+1)%3]
        Lh=fft.rfftn(L,workers=2)
        T+=np.real(h[i].conj()*Lh)*weight
    P=float(np.sum(k2*T)); Ts=float(T.sum())
    assert abs(Ts)<1e-12
    mu=Z/E
    sig2=m2/E-mu**2
    muprime=P/E-2*nu*sig2
    high=np.maximum(k2-mu,0)
    X=float(np.sum(e*high**2)/E)
    a=float(np.sum(e*high)/E)
    source=float(np.sum(T*high**2)/E)
    visc=float(2*nu*np.sum(e*high**3)/E)
    drift=2*muprime*a
    measures=[]
    for tau in (.04,.1,.2,.4,.8,1.6):
        g=-np.expm1(-2*nu*tau*k2)
        W=float(np.sum(g*e)); B=float(np.sum(g*T))
        Dfast=float(2*nu*np.sum(k2*g*e))
        measures.append(dict(tau=tau,fast_stock=W,normalized_fast=W/E,transfer=B,fast_viscous=Dfast,stock_prime=B-Dfast,fast_fraction=Dfast/(2*nu*Z),heat_rate=W/tau))
    bands=[]
    cut=[0,2,4,8,16,32,64,128]
    for lo,hi in zip(cut,cut[1:]):
        b=(r>=lo)&(r<hi)
        Ei,Zi,Mi=mom(e*b)
        bands.append(dict(k_lo=lo,k_hi=hi,E=Ei,Z=Zi,D=2*nu*Mi,T=float(np.sum(T[b]))))
    return dict(t=t,E=E,Z=Z,D=D,P=P,H=P-D,total_transfer_residual=Ts,mu=mu,variance=sig2,muprime=muprime,high_variance=X,high_variance_T=source,high_variance_visc=visc,high_variance_drift=drift,high_variance_prime=source-visc-drift,heat_measures=measures,bands=bands)
def pair(h,t,g,s,nu):
    tau=s-t;assert tau>0
    a=h*np.exp(-nu*tau*k2);i=g-a
    ei=e_spec(h); eg=e_spec(g); eh=e_spec(a)
    E0,Z0,D0=mom(ei); E1,Z1,D1=mom(eg); EH,ZH,DH=mom(eh)
    # per norm: observed endpoint minus pure-heat endpoint = cross+positive impulse
    qs=[]
    for m,c in enumerate((1.,1.,2*nu)):
        x=c*ip(a,i,m); y=c*.5*ip(i,i,m)
        diff=(E1-EH,Z1-ZH,D1-DH)[m]*c
        assert abs(diff-(x+y))<1e-11
        qs.append(dict(moment=('E','Z','D')[m],at_start=(E0,Z0,D0)[m]*c,at_end=(E1,Z1,D1)[m]*c,heat_endpoint=(EH,ZH,DH)[m]*c,nonlinear_endpoint_correction=diff,cross=x,impulse_square=y,defect=diff-x-y))
    actual=E0-E1; heat=E0-EH; delay=actual-heat
    return dict(start=t,end=s,tau=tau,actual_kinetic_loss=actual,heat_kinetic_loss=heat,nonlinear_delay_loss=delay,extra_fraction=delay/heat,moments=qs)
records=[];pairs=[]
prev=None
for name,sha in sources:
    h,t,nu=read(name,sha)
    records.append(dict(source_sha256=sha,**state(h,t,nu)))
    if prev is not None:pairs.append(pair(prev[0],prev[1],h,t,nu))
    prev=(h,t)
# long endpoint window
h0,t0,nu=read(*sources[0]);pairs.append(pair(h0,t0,prev[0],prev[1],nu))
print(json.dumps(dict(records=records,pairs=pairs),indent=2))
