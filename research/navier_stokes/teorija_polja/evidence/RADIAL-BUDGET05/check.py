"""Dissipation-weighted radial capacity: periodic Galerkin regression, not R3 certificate."""
import json, math, sys
from pathlib import Path
from fractions import Fraction as F
from random import Random
import numpy as np


def exact():
    # Layer-cake shell coefficients, signed vs positive part and sup envelope.
    rng=Random(519); checks=0
    for _ in range(1500):
        n=8
        b=[F(rng.randrange(0,40),rng.randrange(1,11)) for j in range(n)]
        g=[F(rng.randrange(0,40),rng.randrange(1,11)) for j in range(n)]
        A=[sum(b[:j+1]) for j in range(n)]
        assert sum(b[j]*sum(g[j:]) for j in range(n))==sum(A[j]*g[j] for j in range(n)); checks+=1
        h=[F(j+1)*g[j] for j in range(n)]
        nu=F(rng.randrange(1,20),13)
        z=[A[j]*g[j]-nu*h[j] for j in range(n)]
        assert max(sum(z),0)<=sum(max(x,0) for x in z); checks+=1
        qmax=max(A[j]/(nu*(j+1)) for j in range(n))
        assert sum(A[j]*g[j] for j in range(n))<=qmax*nu*sum(h); checks+=1
        assert sum(z)<=max(qmax-1,0)*nu*sum(h); checks+=1
    return checks

class Grid:
    def __init__(self,n):
        self.n=n
        k=np.rint(np.fft.fftfreq(n,1/n)).astype(int)
        self.k=np.array(np.meshgrid(k,k,k,indexing='ij'))
        self.x=np.sum(self.k*self.k,axis=0);self.mask=np.max(abs(self.k),axis=0)<n/3
        self.safe=np.maximum(self.x,1)
    def proj(self,u):return (u-self.k*np.sum(self.k*u,axis=0)/self.safe)*self.mask
    def inv(self,u):return np.fft.ifftn(u,axes=(-3,-2,-1),norm='forward').real
    def hat(self,u):return np.fft.fftn(u,axes=(-3,-2,-1),norm='forward')
    def N(self,u):return self.proj(self.hat(np.cross(self.inv(u),self.inv(1j*np.cross(self.k,u,axis=0)),axis=0)))
    def adv(self,u):
        v=self.inv(u)
        return -self.proj(self.hat(sum(v[j]*self.inv(1j*self.k[j]*u) for j in range(3))))
    def initial(self,seed,amp):
        rng=np.random.default_rng(seed);u=np.zeros(self.k.shape,complex)
        modes=[(1,1,0),(0,1,2),(2,0,1),(3,2,1),(4,-2,1),(5,1,-2),(2,4,3),(4,3,-2),(6,-1,2)]
        for k in modes:
            v=rng.normal(size=3)+1j*rng.normal(size=3);q=np.array(k);v-=q*np.dot(q,v)/np.dot(q,q)
            v*=amp/(len(modes)**.5*(1+np.linalg.norm(q)/3))
            u[(slice(None),)+k]=v;u[(slice(None),)+tuple(-i for i in k)]=v.conj()
        return self.proj(u)
    def strain(self,u):
        return np.array([[self.inv(.5j*(self.k[j]*u[i]+self.k[i]*u[j])) for j in range(3)] for i in range(3)])
    def ip(self,u,v):return float(np.sum((u.conj()*v).real))
    def step(self,u,nu,dt):
        f=lambda v:self.N(v)-nu*self.x*v
        a=f(u);b=f(u+dt*a/2);c=f(u+dt*b/2);d=f(u+dt*c)
        return self.proj(u+dt*(a+2*b+2*c+d)/6)

def row(g,u,nu,t,seed,dt):
    x=g.x;w=u*(x>=9);v=u-w
    N=g.N(u);Nw=g.N(w);Nadv=g.adv(u)
    G=g.ip(u,x*u);H=g.ip(u,x*x*u);Hw=g.ip(w,x*x*w);Hl=H-Hw
    P=g.ip(x*u,N);Pw=g.ip(x*w,Nw)
    S=g.strain(w);Sall=g.strain(u);Sv=g.strain(v)
    omega=g.inv(1j*np.cross(g.k,w,axis=0))
    p_phys=float(np.mean(np.einsum('i...,ij...,j...->...',omega,S,omega,optimize=True)))
    tr3=float(np.mean(np.einsum('ij...,jk...,ki...->...',S,S,S,optimize=True)))
    strain_abs=np.sqrt(np.sum(S*S,axis=(0,1)))
    u2=np.sum(abs(w)**2,axis=0);sv2=np.sum(abs(v)**2,axis=0)
    b=np.bincount(x.ravel(),weights=(np.sqrt(x*u2/2)).ravel())
    en=np.bincount(x.ravel(),weights=(x*u2).ravel(),minlength=len(b))
    A=np.cumsum(b);rr=np.arange(len(A));cap=2/np.sqrt(6)*float(A@en)
    A_low=float(np.sqrt(x*sv2/2).sum());mixed=2*A_low*G
    signed=cap-nu*Hw
    positive=float(np.maximum(2*A/np.sqrt(6)-nu*rr,0)@en)
    sel=(en>0)&(rr>0);qmax=float(np.max(2*A[sel]/(np.sqrt(6)*nu*rr[sel]))) if sel.any() else 0.
    uniform=qmax*nu*Hw
    layer=float(A@en)/2
    defects=[abs(Pw-p_phys),abs(Pw+4/3*tr3),abs(g.ip(u,N)),float(np.sqrt(g.ip(N-Nadv,N-Nadv)))]
    assert max(defects)<1e-8*max(1.,G,abs(P),abs(Pw))
    assert Pw<=cap+1e-9 and abs(P-Pw)<=mixed+1e-9
    assert P-nu*H<=mixed-nu*Hl+signed+1e-9
    assert signed<=positive+1e-9 and cap<=uniform+1e-9
    # Nonpolynomial |S|^3 is a sampled spatial quadrature, not exact PDE integration.
    sampled_cube=float(np.mean(strain_abs**3));assert sampled_cube<=3*layer+1e-9
    return dict(n=g.n,seed=seed,nu=nu,dt=dt,t=t,G=G,Hw=Hw,energy=g.ip(u,u)/2,stretch=P,high_stretch=Pw,cap=cap,uniform_cap=uniform,qmax=qmax,signed_excess=signed,positive_only=positive,low_bound=mixed,layer_sample_ratio=sampled_cube/(3*layer) if layer else 0.,max_identity_defect=max(defects))

def main():
    rows=[]; paths=[]
    for seed,amp,nu in [(51,.12,.08),(51,.12,.029),(52,.65,.008)]:
        for n,dt in [(24,.005),(24,.0025),(32,.005)]:
            g=Grid(n);u=g.initial(seed,amp);T=.04;steps=round(T/dt);rr=[]
            for i in range(steps+1):
                if i%(steps//4)==0:rr.append(row(g,u,nu,i*dt,seed,dt))
                if i<steps:u=g.step(u,nu,dt)
            rows+=rr
            # fixed dimensional reference enstrophy, initial value for each input
            Gref=rr[0]['G'];ts=[r['t'] for r in rr]
            primitive=float(np.trapezoid([r['signed_excess']/(r['G']+Gref) for r in rr],ts));positive=float(np.trapezoid([r['positive_only']/(r['G']+Gref) for r in rr],ts))
            paths.append(dict(seed=seed,n=n,nu=nu,dt=dt,primitive=primitive,positive_only_primitive=positive,cap_ratio=max(r['cap']/r['uniform_cap'] for r in rr if r['uniform_cap']),max_q=max(r['qmax'] for r in rr),max_stretch_defect=max(r['max_identity_defect'] for r in rr)))
    o=dict(scope='9 short periodic Galerkin evolutions, sampled diagnostics, not interval PDE proof',exact_checks=exact(),rows=rows,paths=paths,max_identity=max(r['max_identity_defect'] for r in rows),max_layer_sample_ratio=max(r['layer_sample_ratio'] for r in rows),max_cap_ratio=max(r['cap']/r['uniform_cap'] for r in rows if r['uniform_cap']),min_cap_ratio=min(r['cap']/r['uniform_cap'] for r in rows if r['uniform_cap']),negative_signed=int(sum(r["signed_excess"]<0 for r in rows)),positive_signed=int(sum(r["signed_excess"]>0 for r in rows)),local_exceedance_absorbed=int(sum(r['qmax']>1 and r['signed_excess']<0 for r in rows)),global_R3='OPEN')
    Path(sys.argv[1] if len(sys.argv)>1 else 'result.json').write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in o.items() if k!='rows'},indent=2))
if __name__=='__main__':main()
