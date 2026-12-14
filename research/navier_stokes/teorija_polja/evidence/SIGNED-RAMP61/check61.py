import json, math, sys
from fractions import Fraction as F
from random import Random
import numpy as np

rho=F(1,16)
def clip(x):return min(F(1),max(F(0),x))
def weights(r,K):
    U=clip((4*r*r-K*K)/(3*K*K)); W=clip((r*r-K*K)/(3*K*K))
    return U,W,W-rho*U

def rational():
    rng=Random(611214); checks=0
    for _ in range(5000):
        K=F(rng.randrange(1,100),rng.randrange(1,20)); r=K*F(rng.randrange(0,500),100); s=K*F(rng.randrange(0,500),100)
        U,W,V=weights(r,K); U2,W2,V2=weights(s,K)
        assert 0<=W<=U<=1; checks+=1
        assert abs(V-V2)<=F(4,3)/K*abs(r-s); checks+=1
        if U:
            h=W/U; assert r*r>=K*K*(F(1,4)+F(15,4)*h);checks+=1
        if U and U2:
            h=W/U; h2=W2/U2
            assert (r*r-s*s)*(h-h2)>=3*K*K*(h-h2)**2;checks+=1
        assert abs(V)<=1-rho;checks+=1
    return checks

def grid(N):
    k=np.fft.fftfreq(N)*N
    K=np.array(np.meshgrid(k,k,k,indexing='ij')); q2=np.sum(K*K,axis=0); mask=np.all(np.abs(K)<N/3,axis=0); safe=np.where(q2>0,q2,1)
    def project(v):return (v-K*np.sum(K*v,axis=0)/safe)*mask
    def real(v):return np.fft.ifftn(v,axes=(1,2,3),norm='forward').real
    def hat(v):return np.fft.fftn(v,axes=(1,2,3),norm='forward')
    def adv(v,w):
        a=real(v); out=np.zeros_like(a)
        for i in range(3):out+=a[i]*real(1j*K[i]*w)
        return hat(out)
    def inner(v,w):return float(np.vdot(v,w).real)
    def curl(v):return 1j*np.cross(K,v,axisa=0,axisb=0,axisc=0)
    return K,q2,mask,project,real,hat,adv,inner,curl

def run(seed,N,nu,dt):
    K,q2,mask,project,real,hat,adv,inner,curl=grid(N); rng=np.random.default_rng(seed); u=np.zeros((3,N,N,N),complex)
    modes=[(1,0,0),(0,1,1),(1,1,0),(3,2,1),(7,1,2),(8,2,1),(9,2,3),(7,-5,2),(5,7,3)]
    for k in modes:
        v=rng.normal(size=3)+1j*rng.normal(size=3); v-=np.array(k)*np.dot(k,v)/np.dot(k,k); v*=.06/np.linalg.norm(v)
        u[(slice(None),)+tuple(x%N for x in k)]=v;u[(slice(None),)+tuple(-x%N for x in k)]=v.conj()
    u=project(u); E0=inner(u,u)/2; maxerr={k:0. for k in ['rotation','split','commutator','energy','signed']}; capratio=0.; records=[]
    def rhs(v):return -project(adv(v,v))-nu*q2*v
    def audit(v,t):
        nonlocal capratio
        Nadv=-project(adv(v,v)); Nrot=project(hat(np.cross(real(v),real(curl(v)),axisa=0,axisb=0,axisc=0)))
        maxerr['rotation']=max(maxerr['rotation'],math.sqrt(inner(Nadv-Nrot,Nadv-Nrot)))
        dv=Nadv-nu*q2*v;maxerr['energy']=max(maxerr['energy'],abs(inner(v,dv)+nu*inner(v,q2*v)))
        for cut in (8,12):
            Q=2; r=np.sqrt(q2);U=np.clip((4*q2-cut**2)/(3*cut**2),0,1);W=np.clip((q2-cut**2)/(3*cut**2),0,1); V=W-float(rho)*U
            a=v*(r<Q); b=v-a; va=V*v
            Ja=-inner(va,adv(a,v)+adv(v,a)); Jb=-inner(va,adv(b,b)); J=inner(va,Nadv)
            comm=-.5*inner(v,V*adv(a,v)-adv(a,va))-inner(va,adv(v,a))
            maxerr['split']=max(maxerr['split'],abs(J-Ja-Jb));maxerr['commutator']=max(maxerr['commutator'],abs(Ja-comm))
            La=float(np.sum(r*np.sqrt(np.sum(np.abs(a)**2,axis=0))))
            buf=v*(r>=cut/2-Q); cap=((2/3)*(2+Q/cut)+15/16)*La*inner(buf,buf)
            if cap>0:capratio=max(capratio,abs(Ja)/cap)
            assert abs(Ja)<=cap+1e-12
            B=inner(v,U*v)/2;Z=inner(v,V*v)/2;h=np.divide(W,U,out=np.zeros_like(W),where=U>0)
            if B>0:
                q=inner(v,W*v)/(2*B);var=inner(v,U*(h-q)**2*v)/(2*B)
                P=inner(va,dv)+(31/32)*nu*cut**2*Z
                balance=J-nu*inner(v,q2*V*v)+(31/32)*nu*cut**2*Z
                maxerr['signed']=max(maxerr['signed'],abs(P-balance))
                if Z>0:assert P<=J-6*nu*B*cut**2*var+1e-12
                records.append([t,cut,B,Z,J,Ja,Jb,P,var])
    # Audit initial/final fields, short full nonlinear RK4, no assertion of continuum convergence.
    audit(u,0.); steps=round(.012/dt)
    for _ in range(steps):
        k1=rhs(u);k2=rhs(u+dt*k1/2);k3=rhs(u+dt*k2/2);k4=rhs(u+dt*k3);u=project(u+dt*(k1+2*k2+2*k3+k4)/6)
    audit(u,steps*dt)
    assert max(maxerr.values())<1e-10
    return dict(seed=seed,N=N,nu=nu,dt=dt,T=steps*dt,E0=E0,E1=inner(u,u)/2,max_abs_defect=maxerr,remote_ratio=capratio,rows=records)
if __name__=='__main__':
    out=dict(rational_checks=rational(),cases=[run(seed,N,nu,dt) for seed,nu in [(61,.01),(62,.003)] for N,dt in [(32,.002),(48,.002),(32,.001)]],scope='Short dealiased periodic Fourier-Galerkin RK4; two initial fields, paired grid and time changes; sampled identities, not continuum or full-window certification')
    with open(sys.argv[1] if len(sys.argv)>1 else 'ramp61.json','w') as f:json.dump(out,f,indent=2)
    print('rational checks',out['rational_checks'],'runs',len(out['cases']),'rows',sum(len(c['rows']) for c in out['cases']),'max defect',max(max(c['max_abs_defect'].values()) for c in out['cases']),'max remote ratio',max(c['remote_ratio'] for c in out['cases']))
    for c in out['cases']:print(c['seed'],c['N'],c['dt'],c['E1'],c['rows'][-1][7])
