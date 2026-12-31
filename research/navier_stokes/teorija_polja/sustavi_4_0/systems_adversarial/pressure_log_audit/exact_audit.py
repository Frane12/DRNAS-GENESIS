"""Exact Gaussian-rational check on full finite Fourier polynomials and symbolic constants."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import json
import sys
import sympy as sp
from sympy.polys.domains import QQ_I as Q

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'pressure_triad'))
from exact import seeds, K, dot, neg, plus, sq, proj, adv, scale, zero

I=Q(0,1)
def conj(x): return Q(x.x,-x.y)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def inner(a,b):
    return sum((sum((conj(x)*y for x,y in zip(v,b.get(k,(Q.zero,)*len(v)))),Q.zero)
                for k,v in a.items()),Q.zero)
def cross(a,b): return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
def clean(a): return {k:v for k,v in a.items() if any(v)}
def field(rows):
    out={}
    for k,h in zip(K,rows):
        h=tuple(Q(int(z.real),int(z.imag)) for z in h)
        a=scale(Q(1)/Q(2),cross(k,h))
        out[k]=a
        out[neg(k)]=tuple(map(conj,a))
    return clean(out)
def curl(u):return {k:scale(I,cross(k,v)) for k,v in u.items()}
def strain(u):
    return {k:tuple(I*(v[i]*k[j]+v[j]*k[i])/Q(2) for i in range(3) for j in range(3))
            for k,v in u.items()}
def conv(a,b,fun,n):
    out=defaultdict(lambda:(Q.zero,)*n)
    for (p,x),(q,y) in product(a.items(),b.items()):
        k=plus(p,q);out[k]=add(out[k],fun(x,y))
    return clean(out)
def tensor_t(u,S):
    def fun(v,m):
        cols=[cross(v,(m[j],m[3+j],m[6+j])) for j in range(3)]
        return tuple((cols[j][i]+cols[i][j])/Q(2) for i in range(3) for j in range(3))
    return conv(u,S,fun,9)
def tensor_h(u,w):
    def fun(v,o):
        return tuple((v[i]*o[j]+o[i]*v[j])/Q(2)-(dot(v,o)/Q(3) if i==j else Q.zero)
                     for i in range(3) for j in range(3))
    return conv(u,w,fun,9)
def times(a,b,weight=Q.one):
    return clean({k:scale(weight,x) for k,x in a.items()})
def lin(a,b,aa=Q.one,bb=Q.one):
    return clean({k:add(scale(aa,a.get(k,zero)),scale(bb,b.get(k,zero))) for k in a.keys()|b.keys()})
def scalar_add(a,b,ca=Q.one,cb=Q.one):
    return clean({k:add(scale(ca,a.get(k,(Q.zero,))),scale(cb,b.get(k,(Q.zero,)))) for k in a.keys()|b.keys()})
def test(rows):
    u=field(rows);w=curl(u);S=strain(u);Y=strain(w)
    T=tensor_t(u,S);H=tensor_h(u,w)
    c=adv(u,u);b=clean({k:add(scale(Q(-1),v),proj(k,v)) for k,v in c.items()})
    F=clean({k:scale(Q(-1),proj(k,v)) for k,v in c.items()})
    ee=conv(u,u,lambda x,y:(dot(x,y)/Q(2),),1)
    g={k:tuple(I*x*v[0] for x in k) for k,v in ee.items()}
    q=conv(ee,u,lambda e,x:scale(Q(2)*e[0],x),3)
    uv=conv(u,w,lambda x,y:(dot(x,y),),1)
    lu={k:scale(Q(sq(k)),v) for k,v in u.items()}
    P=inner(F,lu); A=inner(lu,lu); G=inner(g,g); W=inner(uv,uv)
    D=inner(q,lu); J=-inner(q,b)
    ss=Q(-1)/Q(6);th=Q(93)/Q(400);d=Q(269)/Q(300)
    ga=Q(454)/Q(269);ell=Q(219)/Q(6725);eta=Q(8)/Q(225)
    C=clean({k:add(scale(Q.one,T.get(k,(Q.zero,)*9)),scale(ss,H.get(k,(Q.zero,)*9))) for k in T.keys()|H.keys()})
    t1=inner(Y,Y)-A/Q(2)
    t2=inner(Y,T)+Q(5)*P/Q(4)
    t3=inner(Y,H)+P/Q(2)
    t4=inner(T,H)-(inner(c,c)-G)/Q(4)
    qpot=clean({k:add(v,scale(Q(-1),proj(k,v))) for k,v in q.items()})
    qsol=clean({k:proj(k,v) for k,v in q.items()})
    K0=inner(qsol,qsol);B0=inner(qpot,qpot)
    rr=lin(qsol,qpot,B0/(K0+B0),-K0/(K0+B0))
    vv=lin(times(c,c,Q(-1)),g,Q.one,-ga)
    qn=K0+B0;u_q=inner(u,q);w_q=inner(w,q)
    up=lin(u,q,Q.one,-u_q/qn);wp=lin(w,q,Q.one,-w_q/qn)
    m11=inner(up,up);m12=inner(up,wp);m22=inner(wp,wp);det=m11*m22-m12*m12
    assert det!=Q.zero
    z1=inner(rr,up);z2=inner(rr,wp)
    alpha=(m22*z1-m12*z2)/det;beta0=(m11*z2-m12*z1)/det
    projected=lin(lin(rr,up,Q.one,-alpha),wp,Q.one,-beta0)
    chistar=inner(projected,projected)
    removed=(m22*z1*z1-2*m12*z1*z2+m11*z2*z2)/det
    vminus=lin(b,g,Q.one,-ga)
    sqr=Q(8)*th*inner(C,C)+d*inner(F,F)+eta*W+d*inner(vminus,vminus)+ell*G
    checks=[t1,t2,t3,t4,D-sqr,inner(rr,rr)-K0*B0/(K0+B0),inner(rr,vv)-J,inner(q,g),inner(F,b),inner(F,g),
            inner(rr,q),inner(vv,q),inner(vv,u),inner(vv,w),inner(projected,u),inner(projected,w),
            inner(projected,q),inner(projected,vv)-J,K0*B0/qn-removed-chistar,
            z1-(B0/qn)*u_q,z2-(B0/qn)*w_q]
    assert checks==[Q.zero]*len(checks),checks
    vals={'A':A,'P':P,'G':G,'D':D,'J':J,'K':K0,'B':B0,'W':W,
          'TH':inner(T,H),'c2_minus_G_over_4':(inner(c,c)-G)/Q(4),
          'chi':K0*B0/qn,'chi_star':chistar,'gram_removed':removed}
    return {k:str(x) for k,x in vals.items()}

def symbolic():
    s,t=sp.symbols('s theta',real=True)
    d=1-t*(1+2*s)**2;k=5+2*s
    gamma=((15+4*s*s)*t-2)/d
    ell=3-t*(1-2*s)**2-d*gamma**2
    eta=1-t*(4+sp.Rational(16,3)*s*s)
    beta=d+t*k*k
    actual=[sp.factor(x.subs({s:-sp.Rational(1,6),t:sp.Rational(93,400)})) for x in (d,gamma,ell,eta,beta)]
    expected=[sp.Rational(269,300),sp.Rational(454,269),sp.Rational(219,6725),sp.Rational(8,225),sp.Rational(149,25)]
    assert actual==expected
    D,C,G,W=sp.symbols('D C G W',real=True) # C=||c||²
    T8=(15*D-43*G-13*C-7*W)/2
    H8=2*(D-G+C)+sp.Rational(10,3)*W
    TH16=4*(C-G)
    C8=T8+s*TH16+s*s*H8
    # D=C+3G+W-4<c,g>. Orthogonality then gives the full sum of squares.
    sqr=t*C8+d*(C+gamma*(C+3*G+W-D)/2+gamma**2*G)+eta*W+ell*G
    assert sp.factor(sqr-D)==0
    assert 16*actual[0]*(actual[4]-actual[0])==sp.Rational(408611,5625)
    return {'s':str(-sp.Rational(1,6)),'theta':str(sp.Rational(93,400)),
            **dict(zip(['d','gamma','ell','eta','beta'],map(str,actual))),
            'threshold':str(sp.Rational(408611,5625)),'symbolic_general_square':'PASS'}

if __name__=='__main__':
    out={'symbolic':symbolic(),'fourier_examples':[test(rows) for rows in seeds],
         'sign_convention':'[u]_x v = u cross v; mean on (2pi)^3','result':'PASS'}
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
