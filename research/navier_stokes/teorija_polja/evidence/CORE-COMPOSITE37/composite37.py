"""Parity-resolved first Picard / hybrid cross-Duhamel certificate, R3."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from math import factorial
import json
import composite36 as prev
c=prev.c; old=c.old; up=old.up; sq=c.sq; NU=c.NU
POLYS=[(Q(1,2),Q(-3,2),Q(2)),(Q(5,2),Q(-13,2),Q(10)),(Q(35,2),Q(-77,2),Q(70)),(Q(315,2),Q(-567,2),Q(630)),(Q(3465,2),Q(-4851,2),Q(6930))]
@lru_cache(maxsize=16384)
def forces(A,B,D,l,r):
    w=1+2*NU*l; z=1+2*NU*r; ql=D*D/z; qh=D*D/w
    ef=up(1/sum(ql**j/factorial(j) for j in range(48)))
    mass=c.PI32_HI/old.power_interval(Q(2),Q(3,2))[0]
    return tuple(up(A*B*ef*old.negpow(w,Q(15+2*j,4))*sq(mass*max(a+b*q+k*q*q for q in (ql,qh)))) for j,(a,b,k) in enumerate(POLYS))
@lru_cache(maxsize=16384)
def part(A,l,r,mode):
    w=1+2*NU*l; z=1+2*NU*r; pw=lambda k:old.negpow(w,k)
    s=Q('.36788')*A*pw(Q(5,2)); H=Q('1.8')*A*pw(3); V=Q('.607')*A*pw(2); G=Q('1.733')*A*pw(Q(5,2))
    if mode=='tangent':
        D=[up(A*A*old.D[j]*r*pw(Q(15+2*j,4))) for j in range(3)]
        M=[up(A*A*Q(k)*r*pw(Q(9+j,2))) for j,k in enumerate(['.565','1.5','4.52'])]
        L=[r*Q(k)*NU*A*A*pw(e) for k,e in [('1.314',Q(19,4)),('2.381',Q(21,4)),('.951',Q(17,4))]]
    else:
        J=up((1-old.power_interval(z,-Q(3,2))[0])/(3*NU))
        D=[up(A*A*old.D[j]*J*pw(Q(5+2*j,4))) for j in range(3)]
        M=[up(A*A*old.M[j]*J*pw(Q(4+j,2))) for j in range(3)]
        L=[Q(0)]*3
    return s,H,V,G,D,M,L

def mix(V,G,H,D,M):return [V*D[1]+G*D[0],2*G*D[1]+V*D[2]+H*D[0],2*V*D[0]]
def selfmix(A,l,V,G,H,D,M):
    w=1+2*NU*l; pw=lambda k:old.negpow(w,k); m=mix(V,G,H,D,M)
    return [min(m[0],2*A*pw(Q(5,2))*D[0]),min(m[1],2*A*pw(Q(5,2))*D[1]+Q('2.7')*A*pw(3)*D[0]),sq(Q(2))*V*D[0]]
def selfwork(D,M):return [M[0]*D[1],M[1]*D[1]+M[0]*D[2],M[0]*D[0]]
def plus(*v):return [sum(a) for a in zip(*v)]
def bounds(A,B,D,l,r,mode,dc):
    i=part(A,l,r,'picard' if mode=='fullpicard' else 'tangent'); j=part(B,l,r,'picard' if mode=='fullpicard' else 'tangent')
    si,Hi,Vi,Gi,di,mi,Li=i; sj,Hj,Vj,Gj,dj,mj,Lj=j
    use_cross=mode!='parity'; dd=dc[:3] if use_cross else [Q(0)]*3
    mm=[up(sq(dc[k+1]*dc[k+2]/(2*c.PI_LO))) for k in range(3)] if use_cross else [Q(0)]*3
    ds=plus(di,dj);ms=plus(mi,mj)
    pp=plus(Li,Lj,selfwork(ds,ms),selfwork(dd,mm))
    mp=plus(selfmix(A,l,Vi,Gi,Hi,di,mi),mix(Vi,Gi,Hi,dj,mj),mix(Vj,Gj,Hj,dd,mm))
    pm=plus(selfmix(B,l,Vj,Gj,Hj,dj,mj),mix(Vj,Gj,Hj,di,mi),mix(Vi,Gi,Hi,dd,mm))
    mn=plus(mix(ms[0],ms[1],ms[2],dd,mm),[Q(0)]*3 if use_cross else prev.cross(A,B,D,l,r))
    R=[up(sq(sum(x[k]**2 for x in (pp,mp,pm,mn)))) for k in range(3)]
    sb=prev.bounds(A,B,D,l,r,'heat')[0]
    return up(sb+ms[1]/2+mm[1]),up(Hi+Hj+ms[2]+mm[2]),*R,ds,dd

def step(A,B,D,t,h,a,b,mode,dc):
    nxt=tuple(up(x+h*y) for x,y in zip(dc,forces(A,B,D,t,t+h))) if mode!='parity' else dc
    s,H,r0,r1,rm,ds,dd=bounds(A,B,D,t,t+h,mode,nxt)
    aw=min(up(old.ex(s*h)*(a+h*r0)),up(sq(old.ex(2*s*h)*(a*a+h*rm*rm/(2*NU)))))
    k=2*s;cc=up(H*aw+r1);bw=up(old.ex(k*h)*(b+h*cc))
    if aw*bw>=c.LIMIT:return None
    theta=up(sq(aw*bw/c.LIMIT))
    if theta>=1:return None
    if aw==0:be=Q(0)
    else:
        d=NU*(1-theta)/aw**2;f=k*b+cc-d*b**3;L=k-3*d*b*b
        I=h*old.ex(max(L,0)*h) if f>=0 else h/(1+max(-L,0)*h)
        be=up(min(bw,b+f*I));assert be>=0
    return aw,be,nxt,dict(t=t+h,h=h,a=aw,b=be,theta=theta,window_ratio=aw*bw/c.LIMIT,r0=r0,r1=r1,dual=rm,cross_D=list(nxt),bwindow=bw)

def gate(A,B,D,t,a,b,mode,dc):
    *_,ds,dd=bounds(A,B,D,t,t,mode,dc)
    w=1+2*NU*t
    pc=up(c.PI32_HI*(A*A+B*B)*c.gstar/(2*NU**2*w**3)+c.mstar*(ds[0]*ds[1]+dd[0]*dd[1])/(2*NU**2))
    ec=up(c.mstar*a*b/(2*NU**2)); return up((sq(pc)+sq(ec))**2),pc,ec

def run(A,B,D,mode,h=Q('.005'),T=Q('.6')):
    a=b=t=Q(0);dc=(Q(0),)*5;rows=[];best=None
    while True:
        total,pc,ec=gate(A,B,D,t,a,b,mode,dc)
        if best is None or total<best:best=total
        if total<c.GATE:status='ENTRY';break
        if t>=T:status='HORIZON';break
        z=min(h,T-t);rec=None
        for _ in range(10):
            rec=step(A,B,D,t,z,a,b,mode,dc)
            if rec is not None:break
            z/=2
        if rec is None:status='ABSORPTION_FAILED';break
        a,b,dc,info=rec;t+=z;rows.append(info)
    assert all(x['theta']<1 and x['window_ratio']<1 for x in rows)
    return dict(A=A,B=B,D=D,mode=mode,T=t,status=status,gate=total,best=best,steps=len(rows),a=a,b=b,rows=rows)
if __name__=='__main__':
    rows=[]
    for A,B,D in [('.62','.62','1'),('.62','.62','2'),('.63','.63','2'),('.64','.64','4'),('.65','.65','4'),('.7','.55','4')]:
        for mode in ('parity','hybrid','fullpicard'):
            x=run(Q(A),Q(B),Q(D),mode);rows.append(x);print(A,B,D,mode,x['status'],float(x['T']),float(x['best']),x['steps'],flush=True)
            Path(__file__).with_name('results37.json').write_text(json.dumps(old.enc(dict(gate=c.GATE,nu=NU,rows=rows)),indent=2))
