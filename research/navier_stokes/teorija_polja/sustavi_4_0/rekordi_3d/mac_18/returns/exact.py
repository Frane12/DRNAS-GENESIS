"""Untruncated rational Fourier derivatives at t=0. No time evolution or grid."""
from collections import defaultdict
from pathlib import Path
import json
import sympy as sp

I=sp.I
R=sp.Rational
s=sp.Symbol("s",real=True)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def add(*terms):
    out=defaultdict(lambda:[0]*3)
    for a,v in terms:
        for k,r in v.items():
            for j in range(3): out[k][j]+=a*r[j]
    return {k:tuple(map(sp.expand,r)) for k,r in out.items() if any(r)}
def ip(a,b):
    return sp.expand(sum(dot(tuple(map(sp.conjugate,a[k])),b[k]) for k in a.keys()&b.keys()))
def L(a):
    return {k:tuple(dot(k,k)*x for x in v) for k,v in a.items()}
def adv(a,b,restrict=None):
    out=defaultdict(lambda:[0]*3)
    for k,v in a.items():
        for l,w in b.items():
            q=tuple(x+y for x,y in zip(k,l))
            if restrict is not None and q not in restrict:continue
            val=-I*dot(v,l)
            if val!=0:
                for j in range(3):out[q][j]+=val*w[j]
    ans={}
    for k,r in out.items():
        if dot(k,k):
            # exact rational (avoid 0/ell as a floating zero)
            p=sp.sympify(dot(k,r))/dot(k,k)
            v=tuple(sp.expand(x-p*y) for x,y in zip(r,k))
            if any(v):ans[k]=v
    return ans
def real_modes(modes):
    a={k:tuple(sp.sympify(x)/2 for x in v) for k,v in modes.items()}
    a.update({tuple(-j for j in k):tuple(map(sp.conjugate,v)) for k,v in a.items()})
    assert all(sp.expand(dot(k,v))==0 for k,v in a.items())
    return a
def nem(scale):
    return real_modes({(1,-1,-1):(-1,-2,1),(0,1,0):(1,0,0),(0,1,1):(0,-1,1),
                       (1,-1,0):(-2*scale,-2*scale,2*scale),(1,-2,-2):(0,I/10,-I/10)})
def pair(b):
    e=R(3,25)
    return real_modes({(1,0,0):(0,0,1),(0,1,0):(-I,0,e),(0,0,1):(e,-I*e,0),
                       (1,-1,0):(0,0,b/2),(1,1,0):(0,0,-b/2)})
def friction(u,nu):
    Lu=L(u)
    N=adv(u,u)
    f=add((1,N),(-nu,Lu))
    j=add((1,adv(u,f)),(1,adv(f,u)),(-nu,L(f)))
    # Only frequencies tested by Lu contribute to <Lu,u_ttt>.
    jerk=add((1,adv(j,u,u)),(2,adv(f,f,u)),(1,adv(u,j,u)),(-nu,L(j)))
    band={k:v for k,v in u.items() if 4<=dot(k,k)<16}
    hi={k:v for k,v in f.items() if dot(k,k)>=16}
    assert all(dot(k,k)<16 for k in u)
    return dict(E=ip(u,u)/2,Z=ip(Lu,u)/2,P=ip(Lu,N),D=nu*ip(Lu,Lu),
                Y=ip(Lu,f),Yp=ip(L(f),f)+ip(Lu,j),
                Ypp=3*ip(L(f),j)+ip(Lu,jerk),F1=ip(band,N),high_Yp=ip(L(hi),hi))

def main():
    report={}
    for name,v,nu in [('nemP',nem(1),R(35,5631)),('nemM',nem(-1),R(35,5631)),
                       ('tune',nem(s),R(1,250)),('pair',pair(R(1,2)),R(1,250)),
                       ('phase',pair(-R(1,2)),R(1,250))]:
        a=friction(v,nu)
        assert not any(sp.sympify(x).has(sp.Float) for x in a.values())
        print(name,a,flush=True)
        report[name]={k:str(x) for k,x in a.items()}
        if name.startswith('nem'):
            assert a['Y']==0 and a['high_Yp']==R(3,25)
            assert a['Yp']==R(4425750980653,2*754654231800)+(R(9,2) if name=='nemP' else -R(9,2))
        if name=='tune':
            print(sp.polys.polytools.intervals(sp.Poly(a['Yp'],s),eps=R(1,10000)))
    # Simultaneous criticality Y=Yp=0 with positive viscosity.
    nu=R(35,100)/(24*s**2+R(3231,100))
    # Local jets are quadratic in nu for Yp, cubic for Ypp.
    # Interpolate polynomial in viscosity before the rational substitution.
    av=[friction(nem(s),R(i,250)) for i in range(4)]
    def val(k):
        x=sp.Symbol("x")
        v=sp.interpolate([(R(i,250),a[k]) for i,a in enumerate(av)],x)
        return sp.factor(v.subs(x,nu))
    assert val("Y")==0 and val("F1")==R(1,20)
    p,q=val('Yp'),val('Ypp')
    lo,hi=-R(3,4),-R(7,10)
    assert p.subs(s,lo)<0 and p.subs(s,hi)>0
    def certify(x):
        num,den=sp.fraction(sp.factor(x))
        for poly in (num,den):
            assert sp.Poly(poly,s).count_roots(lo,hi)==0
        assert x.subs(s,hi)>0
    certify(sp.diff(p,s))
    certify(-q)
    report['double_zero']=dict(nu=str(nu),Yp=str(p),Ypp=str(q),bracket=[str(lo),str(hi)],
                               derivative_positive=True,Ypp_negative=True)
    print("double zero",p,q,flush=True)
    assert report['pair']['P']=='1/8' and report['phase']['P']=='-1/8'
    Path('exact.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__': main()
