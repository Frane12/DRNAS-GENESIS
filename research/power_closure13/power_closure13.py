import json, sys
import numpy as np
from scipy.fft import fftn, ifftn

def run(n, nu, dt, steps, seed=13):
    rng=np.random.default_rng(seed)
    k=np.stack(np.meshgrid(*([np.fft.fftfreq(n,1/n)]*3), indexing='ij'))
    q=np.sum(k*k,axis=0); mask=np.max(abs(k),axis=0)<n/3
    den=np.where(q>0,q,1)
    def fft(x): return fftn(x,axes=(-3,-2,-1),norm='forward')
    def inv(x): return ifftn(x,axes=(-3,-2,-1),norm='forward').real
    def proj(v): return (v-k*np.sum(k*v,axis=0)/den)*mask
    def norm(v): return float(np.sqrt(np.sum(abs(v)**2)))
    def ip(a,b): return float(np.vdot(a,b).real)
    def curl(v): return 1j*np.cross(k,v,axisa=0,axisb=0,axisc=0)
    def nonlin(v): return proj(fft(np.cross(inv(v),inv(curl(v)),axisa=0,axisb=0,axisc=0)))
    def rhs(v): return nonlin(v)-nu*q*v
    v=proj(fft(rng.normal(size=(3,n,n,n))))*np.exp(-q/10); v[:,0,0,0]=0; v/=norm(v)
    cuts=(2,4,6); rows=[]; energies=[]; diss=[]
    for i in range(steps+1):
        f=rhs(v); e=.5*norm(v)**2; d=nu*float(np.sum(q*abs(v)**2)); energies.append(e); diss.append(d)
        for K in cuts:
            h=v*(q>=K*K); l=v-h; H=norm(h); F=.5*H*H; Dh=nu*float(np.sum(q*abs(h)**2))
            a=nonlin(l)*(q>=K*K); A=norm(a); J=ip(h,f)+Dh
            g=np.stack([inv(1j*k[j]*l) for j in range(3)],axis=1)
            S=.5*(g+g.swapaxes(0,1)); hp=inv(h)
            deform=-float(np.mean(np.einsum('i...,ij...,j...->...',hp,S,hp)))
            sigma=float(np.sum(np.sqrt(q)*np.sqrt(np.sum(abs(l)**2,axis=0))))
            direct=ip(h,a); residual=abs(J-direct-deform)
            margin=A*H+(sigma-nu*K*K)*H*H-ip(h,f)
            rows.append(dict(t=i*dt,K=K,F=F,J=J,A=A,sigma=sigma,identity=residual,margin=margin,dominance=sigma/(nu*K*K),net=ip(h,f)))
        if i<steps:
            b=rhs(v+dt*f/2); c=rhs(v+dt*b/2); z=rhs(v+dt*c); v=proj(v+dt*(f+2*b+2*c+z)/6)
    out=dict(n=n,nu=nu,dt=dt,steps=steps,E0=energies[0],E1=energies[-1],balance=abs(energies[-1]-energies[0]+np.trapz(diss,dx=dt)),max_identity=max(r['identity'] for r in rows),min_margin=min(r['margin'] for r in rows),violations=sum(r['margin'] < -1e-10 for r in rows),states=len(rows),cuts=[])
    for K in cuts:
        rr=[r for r in rows if r['K']==K]; out['cuts'].append(dict(K=K,F0=rr[0]['F'],F1=rr[-1]['F'],max_ratio=max(r['dominance'] for r in rr),dominant_states=sum(r['dominance']<1 for r in rr),positive_transfer=sum(r['J']>0 for r in rr),occupation_integral=float(np.trapz([r['F'] for r in rr],dx=dt)),occupation_bound=energies[0]/(2*nu*K*K)))
    return out
if __name__=='__main__':
    cases=[(24,.02,.005,20),(32,.02,.0025,40),(32,.005,.0025,40)]
    if len(sys.argv)>1: cases=[tuple([int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4])])]
    print(json.dumps([run(*c) for c in cases],indent=2))
