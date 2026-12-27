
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
    assert delta>0 and H==B/(4*nu)-nu*Z*Z/U-N/(4*nu)
    H1=ip(at,b)+ip(a,bt)-2*nu*ip(a,at)
    assert Ztt==2*H1
    return dict(n=len(ks),nu=nu,H=H,delta=delta,delta_prime=delta1,delta_second=delta2,L_prime=N1/(4*nu),L_second=N2/(4*nu),Hprime=H1,w_modes=len(w),wt_modes=len(wt),btt_modes=len(btt),strict_triple=(H>0 and delta1<0 and delta2<0),float={k:float(v) for k,v in [('H',H),('delta',delta),('delta_prime',delta1),('delta_second',delta2),('Hprime',H1),('L_prime',N1/(4*nu)),('L_second',N2/(4*nu))]})
CASES = [{"ks":[[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1]],"x":[-2,-3,1,1,0,1,0,0,-1447,-1088,37960,33188,0,-1,-2,1,-1,0,1,2,5585,395,9674,638,5449,601,10480,1090,3645,-29,7570,-87],"nu":"106575163925552545393557/123046204851807526036000"},{"ks":[[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1]],"x":[1,0,0,0,1,0,0,0,-362497,-351958,10000000,9997318,1,0,0,0,1,0,0,0,2014949,2153,3503173,-474,1060914,1449,2001310,259,473764,551,1084982,-280],"nu":"1256089798451175380847/1202796828297899000000"},{"ks":[[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1],[-3,-2,-2],[4,2,2],[-4,-1,-1],[-2,0,0]],"x":[1,0,0,0,1,0,0,0,-367554,-367555,10000000,9995881,1,0,0,0,1,0,0,0,2008157,402,3516201,766,1003026,565,1905939,1105,583478,-94,1211083,-179,-103489,25,64581,-17,-22321,36,-16016,23,62,8,-2099,-21,-2998,1497,-90027,44964],"nu":"2201983249065824413441680019339/1641043321645468658269322910800"},{"ks":[[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1],[-3,-2,-2],[4,2,2],[-4,-1,-1],[-2,0,0],[-5,-3,-3],[5,2,2],[-6,-3,-3],[-3,0,0]],"x":[1,0,0,0,1,0,0,0,-367290,-367285,10000000,9996442,1,0,0,0,1,0,0,0,2008554,349,3516091,662,1002416,485,1905136,950,582643,-86,1211222,-166,-104659,20,65496,-13,-23351,31,-16916,20,-414,1,24,-1,-3186,1592,-90894,45410,-6634,1,380,0,-6292,2,-5589,1,56,1,-22,0,-123,41,-1013,338],"nu":"18841412207680189542535966246937/16476229650126106926592807741200"},{"ks":[[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1],[-3,-2,-2],[4,2,2],[-4,-1,-1],[-2,0,0],[-5,-3,-3],[5,2,2],[-6,-3,-3],[-3,0,0],[7,4,4],[7,3,3],[8,4,4],[-5,-1,-1],[2,-1,-1],[-9,-4,-4],[0,-1,-1],[1,-1,-1],[-8,-3,-3],[6,2,2],[-9,-5,-5],[-4,-3,-3],[2,2,2],[-6,-1,-1],[0,2,2],[6,4,4]],"x":[1,0,0,0,1,0,0,0,-367261,-367256,10000000,9996540,1,0,0,0,1,0,0,0,2008604,339,3516108,643,1002392,470,1905099,923,582577,-85,1211342,-162,-104616,19,65437,-13,-23377,30,-16952,19,-364,1,44,-1,-3204,1602,-90921,45423,-6654,1,378,0,-6250,2,-5589,1,32,1,-14,0,-114,38,-984,329,169,0,-81,0,-196,0,-22,0,-20,0,9,0,40,0,-110,0,-26,0,68,1,105,0,42,0,5,1,-28,1,4,1,-5,-1,28,0,9,0,40,0,-17,0,5,0,6,0,-5,0,-8,0,50,1,14,0,1,0,85,0,-79,0,-37,0,0,0,-3,0],"nu":"3658021330346948546356077297777/3295427248595514532803118057360"},{"ks":[[1,1,0],[2,0,1],[3,1,1]],"x":[0,-3000,1000,-3000,0,1000,0,-4000,-1000,-2000,-1000,-3000],"nu":"7983/74726"},{"ks":[[0,0,1],[0,1,0],[1,0,0],[1,1,0],[1,0,1],[0,1,1],[1,1,1],[2,1,1]],"x":[-2,-3,1,1,0,0,0,1,-1447,-1088,37960,33188,0,-1,-2,1,-1,0,1,2,5585,395,9674,638,5449,601,10480,1090,3645,-29,7570,-87],"nu":"3149645143097/22468315378000"}]
if __name__=="__main__":
    for i,c in enumerate(CASES):
        row=jet(c['ks'],c['x'],Q(c['nu']))
        print(json.dumps(dict(id=i,**row),default=str,separators=(',',':')),flush=True)
