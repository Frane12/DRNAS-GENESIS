"""Whole-space two-axis Gaussian reference; rational sufficient bounds, not DNS."""
from fractions import Fraction as Q
from math import comb,factorial
from pathlib import Path
import json
import composite35 as c
old=c.old; up=old.up; sq=c.sq; NU=c.NU
# Exact cross Gaussian moments; see derive_cross.py for an independent symbolic derivation.
# q=(D/sqrt(w))^2. The squared unprojected norms use these convex quadratics.
POLYS=((Q(1,2),Q(-3,2),Q(2)),(Q(5,2),Q(-13,2),Q(10)),(Q(7,8),Q(0),Q(2)))
def cross(A,B,D,l,r):
    w=1+2*NU*l; z=1+2*NU*r; pw=lambda k:old.negpow(w,k)
    ql=D*D/z; qh=D*D/w
    ef=up(1/sum(ql**j/factorial(j) for j in range(48)))
    mass=c.PI32_HI/old.power_interval(Q(2),Q(3,2))[0]
    result=[]
    for coeff,power in zip(POLYS,(Q(15,4),Q(17,4),Q(13,4))):
        def pol(q):return coeff[0]+coeff[1]*q+coeff[2]*q*q
        top=max(pol(ql),pol(qh))
        result.append(up(A*B*ef*pw(power)*sq(mass*top)))
    return tuple(result)

def part(A,l,r,ref):
    w=1+2*NU*l; pw=lambda k:old.negpow(w,k)
    if ref=='heat':d0=d1=d2=m0=m1=m2=Q(0)
    elif ref=='tangent':
        d0,d1,d2=[up(A*A*old.D[j]*r*pw(Q(15+2*j,4))) for j in range(3)]
        m0,m1,m2=[up(A*A*Q(k)*r*pw(Q(9+j,2))) for j,k in enumerate(['.565','1.5','4.52'])]
    else:raise ValueError(ref)
    return Q('.36788')*A*pw(Q(5,2)),Q('1.8')*A*pw(3),Q('.607')*A*pw(2),Q('1.733')*A*pw(Q(5,2)),d0,d1,d2,m0,m1,m2

def bounds(A,B,D,l,r,ref):
    i=part(A,l,r,ref);j=part(B,l,r,ref)
    si,Hi,Vi,Gi,di0,di1,di2,mi0,mi1,mi2=i
    sj,Hj,Vj,Gj,dj0,dj1,dj2,mj0,mj1,mj2=j
    bi=c.bounds(A,l,r,ref);bj=c.bounds(B,l,r,ref)
    cross0,cross1,crossm=cross(A,B,D,l,r)
    for X,Y in [(i,j),(j,i)]:
        _,HX,VX,GX,dx0,dx1,dx2,mx0,mx1,mx2=X
        _,HY,VY,GY,dy0,dy1,dy2,my0,my1,my2=Y
        cross0+=VX*dy1+GX*dy0+mx0*dy1
        cross1+=2*GX*dy1+VX*dy2+HX*dy0+mx1*dy1+mx0*dy2
        crossm+=2*VX*dy0+mx0*dy0
    w=1+2*NU*l;z=1+2*NU*r;R=D*D/z
    if R>=2:
        f=up(R/2/sum((R/2)**n/factorial(n) for n in range(48)))
        sbase=min(si+sj,max(si+min(sj,B*old.negpow(w,Q(5,2))*f),sj+min(si,A*old.negpow(w,Q(5,2))*f)))
    else:sbase=si+sj
    return tuple(map(up,(sbase+(mi1+mj1)/2,Hi+Hj+mi2+mj2,bi[2]+bj[2]+cross0,bi[3]+bj[3]+cross1,bi[4]+bj[4]+crossm,di0+dj0,di1+dj1)))

def window(A,B,D,t,h,a,b,ref):
    s,H,r0,r1,rm,*_=bounds(A,B,D,t,t+h,ref)
    aw0=up(old.ex(s*h)*(a+h*r0));aw1=up(sq(old.ex(2*s*h)*(a*a+h*rm*rm/(2*NU))));aw=min(aw0,aw1)
    k=2*s;cc=up(H*aw+r1);bw=up(old.ex(k*h)*(b+h*cc))
    if aw*bw>=c.LIMIT:return None
    theta=up(sq(aw*bw/c.LIMIT))
    if theta>=1:return None
    if aw==0:be=Q(0)
    else:
        d=NU*(1-theta)/aw**2;f=k*b+cc-d*b**3; L=k-3*d*b*b
        I=h*old.ex(max(L,0)*h) if f>=0 else h/(1+max(-L,0)*h)
        be=up(min(bw,b+f*I)); assert be>=0
    return aw,be,dict(t=t+h,h=h,a=aw,b=be,theta=theta,window_ratio=aw*bw/c.LIMIT,bwindow=bw,r0=r0,r1=r1,dual=rm,s=s,H=H)

def gate(A,B,D,t,a,b,ref):
    *_,d0,d1=bounds(A,B,D,t,t,ref)
    w=1+2*NU*t
    base=c.PI32_HI*(A*A+B*B)*c.gstar/(2*NU**2*w**3)
    pc=up(base+c.mstar*d0*d1/(2*NU**2)); ec=up(c.mstar*a*b/(2*NU**2))
    return up((sq(pc)+sq(ec))**2),pc,ec

def run(A,B,D,ref,h=Q('.005'),T=Q('.6')):
    a=b=t=Q(0);rows=[];best=None
    while True:
        total,pc,ec=gate(A,B,D,t,a,b,ref)
        if best is None or total<best[0]:best=(total,t)
        if total<c.GATE:status='ENTRY';break
        if t>=T:status='HORIZON';break
        step=min(h,T-t);rec=None
        for _ in range(10):
            rec=window(A,B,D,t,step,a,b,ref)
            if rec is not None:break
            step/=2
        if rec is None:status='ABSORPTION_FAILED';break
        a,b,info=rec;t+=step;rows.append(info)
    return dict(A=A,B=B,D=D,ref=ref,status=status,T=t,gate=total,reference=pc,error=ec,a=a,b=b,best=best[0],best_t=best[1],steps=len(rows),peak_ratio=max((x['window_ratio'] for x in rows),default=Q(0)),rows=rows)

if __name__=='__main__':
    rows=[]
    for A,B,D in [('.62','.62','4'),('.62','.62','2'),('.62','.62','2.5'),('.62','.62','3'),('.64','.64','4'),('.63','.63','3'),('.63','.63','4'),('.65','.65','4'),('.7','.55','4'),('.62','.62','1'),('.60','.60','1')]:
        for ref in ('heat','tangent'):
            x=run(Q(A),Q(B),Q(D),ref);rows.append(x);print(A,B,D,ref,x['status'],float(x['T']),float(x['best']),x['steps'],flush=True)
    assert all(w['theta']<1 and w['window_ratio']<1 for v in rows for w in v['rows'])
    assert all(v['gate']<c.GATE for v in rows if v['status']=='ENTRY')
    Path(__file__).with_name('composite36_results.json').write_text(json.dumps(old.enc(dict(gate=c.GATE,nu=NU,rows=rows)),indent=2))
