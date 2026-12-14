"""Independent sparse countercontrol and full dealiased periodic NS short-time check."""
import numpy as np, json, math
from scipy import fft
from pathlib import Path
from fractions import Fraction as F
from random import Random
K=8;nu=.01; c=nu**2/(16*K);A0=319/32;C0=279/256;root0=339.1
lo,hi=.04,.05
for _ in range(60):
    z=(lo+hi)/2
    if A0/(10+z)+A0/(A0+z/2)-1>(root0/64-4)*A0/(12*C0):lo=z
    else:hi=z
z=(lo+hi)/2;a=c/z
b={}
def wave(k,v):
    b[k]=np.asarray(v,complex);b[tuple(-x for x in k)]=np.conj(b[k])
wave((3,0,0),[0,.5j,0]);wave((0,0,3),[.05,0,0]);wave((15,5,0),[0,0,math.sqrt(a)]);wave((18,5,0),[0,0,3*math.sqrt(a)])
N={}
for p,up in b.items():
    for l,ul in b.items():
        k=tuple(x+y for x,y in zip(p,l));N[k]=N.get(k,np.zeros(3,complex))-1j*np.dot(up,l)*ul
for k,v in N.items():
    x=np.dot(k,k)
    if x:v-=np.array(k)*np.dot(k,v)/x
A=A0*a;B=10*a;C=C0*a;M=B+c;w=A/(A+c/2);s=C/(A+c/2);P=A/M*s;d=s*(1-w)
def Gf(x):return w*np.clip((x/(2*K)**2-1)/3,0,1)+d*np.clip((x/K**2-1)/3,0,1)-P*np.clip((x/(K/2)**2-1)/3,0,1)
occupied={int(np.dot(k,k)) for k,v in b.items() if np.linalg.norm(v)>0}
new={};src={}
for k,v in N.items():
    x=int(np.dot(k,k));G=Gf(x);m=(x-root0)*G
    if m>0:
        val=G*G*np.vdot(v,v).real/(4*nu*M*m);src[x]=src.get(x,0)+val
        if x not in occupied:new[x]=new.get(x,0)+val
birth=sum(new.values());S=sum(src.values())
rng=Random(261214);checks=0
for _ in range(3000):
    v=[F(rng.randrange(-9,10),rng.randrange(1,8)) for i in range(6)];t=F(1,rng.randrange(1,1000));alpha=F(rng.randrange(-9,10),rng.randrange(1,8));f=[alpha*x for x in v];d1=sum((t*x)**2 for x in v);j1=2*sum(t*x*y for x,y in zip(v,f));s1=sum(y*y for y in f)
    assert (j1*j1/(4*d1) if d1 else 0)==s1;checks+=1
assert birth>0 and birth<S
class Grid:
    def __init__(self,n):
        self.n=n;r=np.rint(fft.fftfreq(n,1/n));self.k=np.array(np.meshgrid(r,r,np.arange(n//2+1),indexing='ij'));self.x=(self.k**2).sum(axis=0).astype(np.int32);self.safe=np.maximum(self.x,1);self.mask=np.max(abs(self.k),axis=0)<n/3;self.wt=np.ones(n//2+1);self.wt[1:-1]=2
    def proj(self,v):return (v-self.k*((self.k*v).sum(axis=0)/self.safe))*self.mask
    def inv(self,v):return fft.irfftn(v,axes=(-3,-2,-1),norm='forward',workers=2)
    def hat(self,u):return fft.rfftn(u,axes=(-3,-2,-1),norm='forward',workers=2)
    def nonlin(self,v):return self.proj(self.hat(np.cross(self.inv(v),self.inv(1j*np.cross(self.k,v,axis=0)),axis=0)))
    def shell(self,u,v):return np.bincount(self.x.ravel(),weights=((u.conj()*v).real.sum(axis=0)*self.wt).ravel())
    def init(self):
        v=np.zeros(self.k.shape,complex)
        for (x,y,z),u in b.items():
            if z>=0:v[:,x%self.n,y%self.n,z]=u
        return v
    def rhs(self,u):return self.nonlin(u)-nu*self.x*u
    def step(self,u,dt):
        k1=self.rhs(u);k2=self.rhs(u+dt*k1/2);k3=self.rhs(u+dt*k2/2);k4=self.rhs(u+dt*k3);return u+dt*(k1+2*k2+2*k3+k4)/6
    def diag(self,u):
        N=self.nonlin(u);E=self.shell(u,u)/2;x=np.arange(len(E));U,W,H=[np.clip((x/z**2-1)/3,0,1) for z in (K/2,K,2*K)];B=float(U@E);A=float(W@E);C=float(H@E);M=B+c;w=A/(A+c/2);s=C/(A+c/2);P=A/M*s;d=s*(1-w);q=4+12*(P-d)/w;G=w*H+d*W-P*U;m=np.maximum((x-q*K*K)*G,0)
        bb=u*(64*self.x.astype(np.int64)**5>=K**4);Nb=self.nonlin(bb);Ub=self.shell(bb,bb);Tb=self.shell(bb,Nb);F2=self.shell(Nb,Nb);dd=nu*m*Ub/M;jj=G*Tb/M;ss=np.divide(G*G*F2,4*nu*M*m,out=np.zeros_like(G),where=m>0);cost=np.divide(jj*jj,4*dd,out=np.zeros_like(dd),where=dd>0);D=float(dd.sum());J=float(jj.sum());S=float(ss.sum());V=float(cost.sum()-J*J/(4*D));empty=~np.isin(x,list(occupied))
        return dict(P=P,D=D,J=J,S=S,V=V,birth_cost=float(cost[empty].sum()),energy=float(E.sum()),energy_defect=float(abs(self.shell(u,N).sum())),source_birth=float(ss[empty].sum()))
if __name__=='__main__':
    out=dict(occupied=sorted(occupied),birth_shells=new,birth=birth,S=S,fraction=birth/S,exact_checks=checks,scope='T3 volume means, fixed smooth initial field; no full passage or R3 conclusion',rows=[])
    for n in (72,96):
        g=Grid(n);u=g.init();r=g.diag(u);r.update(n=n,t=0.,dt=0.);out['rows'].append(r);print(r,flush=True)
        for t in (1e-4,1e-3):
            for steps in (1,2):
                v=u.copy();dt=t/steps
                for _ in range(steps):v=g.step(v,dt)
                r=g.diag(v);r.update(n=n,t=t,dt=dt);out['rows'].append(r);print(r,flush=True)
    print('BIRTH_FINAL',json.dumps(out,allow_nan=False),flush=True);Path(__file__).with_name('birth.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
