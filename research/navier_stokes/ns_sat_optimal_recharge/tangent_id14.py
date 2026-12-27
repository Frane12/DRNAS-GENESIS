
"""Exact NS tangent for ID14, all generated quadratic and cubic outputs."""
from optimal_recharge import *
ks=[[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1]]
x=[-2,-3,1,1,0,1,0,0,-1447,-1088,37960,33188,0,-1,-2,1,-1,0,1,2,5585,395,9674,638,5449,601,10480,1090,3645,-29,7570,-87]
nu=Q("106575163925552545393557/123046204851807526036000")
u=field(ks,x)
def curl(v): return {k:(neg(cross(k,z[1])),cross(k,z[0])) for k,z in v.items()}
def lc(a,b):return {k:cvadd(a.get(k,ZERO),b.get(k,ZERO)) for k in set(a)|set(b)}
def ls(s,a):return {k:cvs(s,v) for k,v in a.items()}
def lap(a):return {k:cvs(norm(k),v) for k,v in a.items()}
def ip(a,b):return sum(cvdot(v,b.get(k,ZERO)) for k,v in a.items())
def conv(a,b):
    # cross convolution, then full Leray; do not truncate outputs.
    out={}
    for p,v in a.items():
        for q,z in b.items():
            k=add(p,q);out[k]=cvadd(out.get(k,ZERO),cvcross(v,z))
    return {k:project(k,v) for k,v in out.items()}
def adv(a,b):
    out={}
    for p,v in a.items():
        for q,z in b.items():
            k=add(p,q);dr,di=dot(v[0],q),dot(v[1],q)
            force=add(scale(di,z[0]),scale(dr,z[1])),sub(scale(di,z[1]),scale(dr,z[0]))
            out[k]=cvadd(out.get(k,ZERO),force)
    return {k:project(k,v) for k,v in out.items()}
a=lap(u);omega=curl(u);b=conv(u,omega)
assert b==adv(u,u)
w=lc(b,ls(-nu,a))
w={k:v for k,v in w.items() if cvnorm(v)}
bt=lc(conv(w,omega),conv(u,curl(w)))
bt2=lc(adv(w,u),adv(u,w))
assert bt==bt2
at=lap(w)
U=ip(u,u);Z=ip(omega,omega);m=Z/U;A=ip(a,a);P=ip(a,b);H=P-nu*A
mt=(2*ip(a,w)*U-Z*2*ip(u,w))/(U*U)
assert mt==2*P/U-2*nu*(A/U-m*m)
c=lc(a,ls(-m,u));ct=lc(lc(at,ls(-mt,u)),ls(-m,w))
d=lc(b,ls(-2*nu,c));dt=lc(bt,ls(-2*nu,ct))
B=ip(b,b);N=ip(d,d);delta=N/B
Bdot=2*ip(b,bt);Ndot=2*ip(d,dt)
ddot=(Ndot-delta*Bdot)/B
Hdot=ip(at,b)+ip(a,bt)-2*nu*ip(a,at)
assert delta==Q("402453349282914623043689271971428224431/2773563263615447183584948580226241405196") and H==Q("285768537602849795669554317294549/30761551212951881509000000000")
print(json.dumps(dict(H=str(H),delta=str(delta),delta_prime=str(ddot),delta_prime_float=float(ddot),B_prime_over_B=float(Bdot/B),Hprime=str(Hdot),Hprime_float=float(Hdot),w_nonzero_modes=len(w),b_t_outputs=len(bt),b_t_nonzero_modes=sum(cvnorm(v)>0 for v in bt.values()),verdict="PASS"),separators=(',',':')))
