
"""Exact second NS jet and relative deficit derivatives, with full frequency sums."""
from optimal_recharge import *
def curl(v): return {k:(neg(cross(k,z[1])),cross(k,z[0])) for k,z in v.items()}
def lc(a,b):return {k:cvadd(a.get(k,ZERO),b.get(k,ZERO)) for k in set(a)|set(b)}
def ls(s,a):return {k:cvs(s,v) for k,v in a.items()}
def lap(a):return {k:cvs(norm(k),v) for k,v in a.items()}
def ip(a,b):return sum(cvdot(v,b.get(k,ZERO)) for k,v in a.items())
def clean(a):return {k:v for k,v in a.items() if cvnorm(v)}

from math import lcm
def integralize(a):
    den=1
    for v in a.values():
        for z in v:
            for x in z:den=lcm(den,Q(x).denominator)
    out={}
    for k,v in a.items():out[k]=tuple(tuple(int(Q(x)*den) for x in z) for z in v)
    return den,out
def finish(out,den):
    return clean({k:project(k,tuple(tuple(Q(x,den) for x in z) for z in v)) for k,v in out.items()})
def conv(a,b):
    ad,aa=integralize(a);bd,bb=integralize(b);out={}
    for p,v in aa.items():
        for q,z in bb.items():
            k=add(p,q);out[k]=cvadd(out.get(k,ZERO),cvcross(v,z))
    return finish(out,ad*bd)
def adv(a,b):
    ad,aa=integralize(a);bd,bb=integralize(b);out={}
    for p,v in aa.items():
        for q,z in bb.items():
            k=add(p,q);dr,di=dot(v[0],q),dot(v[1],q)
            force=add(scale(di,z[0]),scale(dr,z[1])),sub(scale(di,z[1]),scale(dr,z[0]))
            out[k]=cvadd(out.get(k,ZERO),force)
    return finish(out,ad*bd)
def jet(ks,x,nu,check=True):
    u=field(ks,x);a=lap(u);omega=curl(u);b=conv(u,omega)
    w=clean(lc(b,ls(-nu,a)));at=lap(w);wtcurl=curl(w)
    bt=clean(lc(conv(w,omega),conv(u,wtcurl)))
    wt=clean(lc(bt,ls(-nu,at)));att=lap(wt)
    btt=clean(lc(lc(conv(wt,omega),ls(2,conv(w,wtcurl))),conv(u,curl(wt))))
    if check:
        assert b==adv(u,u)
        assert bt==clean(lc(adv(w,u),adv(u,w)))
        assert btt==clean(lc(lc(adv(wt,u),ls(2,adv(w,w))),adv(u,wt)))
    U=ip(u,u);Z=ip(omega,omega);m=Z/U;A=ip(a,a);P=ip(a,b);H=P-nu*A
    Ut=2*ip(u,w); Utt=2*(ip(w,w)+ip(u,wt))
    Zt=2*ip(a,w); Ztt=2*(ip(at,w)+ip(a,wt))
    mt=(Zt-m*Ut)/U; mtt=(Ztt-m*Utt-2*mt*Ut)/U
    assert Ut==-2*nu*Z and Zt==2*H and mt==2*P/U-2*nu*(A/U-m*m)
    c=lc(a,ls(-m,u));ct=lc(lc(at,ls(-mt,u)),ls(-m,w));ctt=lc(lc(lc(att,ls(-mtt,u)),ls(-2*mt,w)),ls(-m,wt))
    d=lc(b,ls(-2*nu,c));dt=lc(bt,ls(-2*nu,ct));dtt=lc(btt,ls(-2*nu,ctt))
    B=ip(b,b);N=ip(d,d);delta=N/B
    B1=2*ip(b,bt);N1=2*ip(d,dt)
    B2=2*(ip(bt,bt)+ip(b,btt));N2=2*(ip(dt,dt)+ip(d,dtt))
    delta1=(N1-delta*B1)/B
    delta2=(N2-delta*B2-2*delta1*B1)/B
    assert delta>0 and 4*nu*H==B-4*nu*nu*Z*Z/U-N
    H1=ip(at,b)+ip(a,bt)-2*nu*ip(a,at)
    assert Ztt==2*H1

    H2=ip(att,b)+2*ip(at,bt)+ip(a,btt)-2*nu*(ip(at,at)+ip(a,att))
    # V=nu*Q removes ν denominator; formulas valid also at ν=0 (Euler jet).
    V=U*H/(Z*Z)
    V1=(Ut*H+U*H1-2*V*Z*Zt)/(Z*Z)
    V2=(Utt*H+2*Ut*H1+U*H2-V*2*(Zt*Zt+Z*Ztt)-4*V1*Z*Zt)/(Z*Z)
    # Independent factor-checked Q'=2EH'/(νZ²)−(νZ/E)Q(2Q+1).
    if nu:
        assert V1/nu==U*H1/(nu*Z*Z)-2*nu*Z/U*(V/nu)*(2*V/nu+1)
    return dict(n=len(ks),nu=nu,U=U,Z=Z,A=A,P=P,H=H,Hprime=H1,Hsecond=H2,V=V,Vprime=V1,Vsecond=V2,Q=V/nu if nu else None,Qprime=V1/nu if nu else None,Qsecond=V2/nu if nu else None,w_modes=len(w),wt_modes=len(wt),btt_modes=len(btt),strict=(H>0 and V1>0 and V2>=0),delta=delta)

