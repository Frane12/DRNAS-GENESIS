"""Synthetic periodic snapshot controls of the annular work split; not a DNS trajectory."""
import numpy as np, json, math
from scipy import fft
from pathlib import Path
from fractions import Fraction as F
from random import Random

def scalar_checks():
    rng=Random(20261214); n=0
    for _ in range(4000):
        K=rng.randrange(1,12); L=rng.randrange(4*K+1,8*K+1)
        z=[rng.randrange(0,81) for _ in range(6)]
        B,A,C=sorted((F(z[0],13),F(z[1],13),F(z[2],13)),reverse=True)
        c=F(z[3]+1,37);r=A/(B+c);s=C/(A+c/2);w=A/(A+c/2);d=s*(1-w);P=r*s
        Ginf=w+d-P
        assert 0<=Ginf<=1;n+=1
        for x in [F(rng.randrange(0,6400),100), F(16*K*K),F(20*K*K),F(0)]:
            W=lambda k:min(F(1),max(F(0),(x/(k*k)-1)/3))
            D=w*W(F(2*K))+d*W(F(K))-P*W(F(K,2))-Ginf
            assert -1<=D<=0;n+=1
            if x>=16*K*K:assert D==0;n+=1
        # Triad separation: no two-input sum in output ball if one input is too remote.
        p=[rng.randrange(-L*2,L*2+1) for _ in range(3)]
        q=[rng.randrange(-L*2,L*2+1) for _ in range(3)]
        p2=sum(a*a for a in p);q2=sum(a*a for a in q);k2=sum((a+b)**2 for a,b in zip(p,q))
        if p2>=L*L and q2<(L-4*K)**2:assert k2>=(4*K)**2;n+=1
        a,b=F(z[4],17),F(z[5],23)
        assert a*a+2*a*b<=2*(a*a+b*b);n+=1
    return n

class Grid:
    def __init__(self,n):
        self.n=n; a=np.rint(fft.fftfreq(n,1/n));self.k=np.array(np.meshgrid(a,a,np.arange(n//2+1),indexing='ij'))
        self.x=(self.k*self.k).sum(axis=0).astype(np.int32);self.safe=np.maximum(self.x,1)
        self.mask=np.max(abs(self.k),axis=0)<n/3;self.wt=np.ones(n//2+1);self.wt[1:-1]=2
    def proj(self,v):return (v-self.k*((self.k*v).sum(axis=0)/self.safe))*self.mask
    def inv(self,v):return fft.irfftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
    def hat(self,u):return fft.rfftn(u,axes=(-3,-2,-1),norm='forward',workers=1)
    def ip(self,a,b):return float(np.sum((a.conj()*b).real*self.wt))
    def N(self,v):return self.proj(self.hat(np.cross(self.inv(v),self.inv(1j*np.cross(self.k,v,axis=0)),axis=0)))
    def adv(self,v):
        u=self.inv(v);return -self.proj(self.hat(sum(u[i]*self.inv(1j*self.k[i]*v) for i in range(3))))

def row(g,v,K,L,nu):
    x=g.x;Q=K/4
    U,W,H=[np.clip((x/d**2-1)/3,0.,1.) for d in (K/2,K,2*K)]
    B,A,C=[g.ip(v,z*v)/2 for z in (U,W,H)]
    c=nu**2/(16*K);M=B+c;w=A/(A+c/2);s=C/(A+c/2);P=A/M*s;d=s*(1-w)
    G=w*H+d*W-P*U;D=G-(w+d-P)
    assert np.max(abs(D[x>=16*K*K]))<1e-14
    b=v*(x>=Q*Q);ell=b*(x<L*L);h=b-ell;lb=ell*(x>=(L-4*K)**2);z=D*ell
    nb=g.N(b);nl=g.N(ell)
    jb=g.ip(G*b,nb);jl=g.ip(G*ell,nl);delta=jb-jl
    dc=g.ip(z,nb-nl)
    a=g.inv(h);q=g.inv(lb)
    direct=0.
    for i in range(3):
        for j in range(3):
            grad=g.inv(1j*g.k[j]*z[i]);direct+=float(np.mean(grad*(a[i]*a[j]+a[i]*q[j]+q[i]*a[j])))
    Lz=float(np.sum(np.sqrt(x)*np.sqrt(np.sum(abs(z)**2,axis=0))*g.wt))
    cap=2*Lz*(g.ip(h,h)+g.ip(lb,lb))
    errors=[abs(jb-g.ip(D*b,nb)),abs(jl-g.ip(D*ell,nl)),abs(delta-dc),abs(delta-direct),abs(g.ip(b,nb)),abs(g.ip(ell,nl))]
    assert max(errors)<1e-10 and abs(delta)<=cap+1e-10
    return dict(n=g.n,K=K,Q=Q,Lambda=L,nu=nu,P=P,Jb=jb,Jband=jl,normalized_uv=delta/M,cap=cap/M,defect=max(errors),cap_ratio=abs(delta)/cap if cap else 0)

if __name__=='__main__':
    rows=[];adv=[]
    for n,seed,nu in [(48,67,.01),(64,67,.01),(64,68,.003)]:
        g=Grid(n);rng=np.random.default_rng(seed)
        v=g.proj(g.hat(rng.normal(size=(3,n,n,n))))*np.exp(-g.x/180)
        v*=math.sqrt(2/g.ip(v,v))
        e=g.N(v)-g.adv(v);adv.append(math.sqrt(g.ip(e,e)))
        for K,L in [(3,15),(4,20),(4,24),(5,23)]:
            rows.append(dict(seed=seed,**row(g,v,K,L,nu)))
    o=dict(scope='synthetic T3 snapshots, independent tensor contraction; not DNS or R3 proof',scalar_checks=scalar_checks(),rows=rows,max_defect=max(r['defect'] for r in rows),max_operator_defect=max(adv),max_cap_ratio=max(r['cap_ratio'] for r in rows),nonzero=sum(abs(r['normalized_uv'])>1e-12 for r in rows))
    Path(__file__).with_name('local05.json').write_text(json.dumps(o,indent=2)+'\n')
    print({k:v for k,v in o.items() if k!='rows'})
