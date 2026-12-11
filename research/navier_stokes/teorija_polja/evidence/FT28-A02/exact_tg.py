"""Exact rational certificate on finite T^3 Galerkin model; no DNS rounding assumption."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
import json,sys
ZERO=(Q(0),)*3

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(s,a):return tuple(s*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def proj(k,a):return add(a,mul(-dot(k,a)/Q(dot(k,k)),k)) if any(k) else a
def accumulate(out,k,a):
    if any(a):out[k]=add(out.get(k,ZERO),a)
def clean(a):return {k:v for k,v in a.items() if any(v)}
def sum_fields(fields):
    out={}
    for field in fields:
        for k,v in field.items():accumulate(out,k,v)
    return clean(out)
def scale(s,a):return clean({k:mul(s,v) for k,v in a.items()})
def sqrt_up(x,scale=10**12):
    if x<0:raise ValueError(x)
    y=x*scale**2
    c=(y.numerator+y.denominator-1)//y.denominator
    t=isqrt(c); return Q(t+(t*t<c),scale)
def norm(a):return sqrt_up(sum(dot(v,v) for v in a.values()))
def gl1(a):return sum(sqrt_up(dot(k,k)*dot(v,v)) for k,v in a.items())
def wl1(a):return sum(sqrt_up(dot(v,v)) for v in a.values())

def run(n=24,order=4,h=Q(1,5)):
    nu=Q(1,50); K2=3*((n-1)//3)**2; m=(2*((n-1)//3)+1)**3
    def keep(k):return all(3*abs(x)<n for x in k)
    def omega(a):return clean({k:mul(-1,cross(k,v)) for k,v in a.items()})
    def B(a,b):
        out={}; w=omega(b)
        for k,v in a.items():
            for l,z in w.items():
                j=add(k,l)
                if keep(j):accumulate(out,j,cross(v,z))
        return clean({k:proj(k,v) for k,v in out.items()})
    def D(a):return scale(-nu,{k:mul(dot(k,k),v) for k,v in a.items()})
    a=[{(x,y,z):(Q(-x,4),Q(y,4),Q(0)) for x,y,z in product((-1,1),repeat=3)}];cache={}
    assert sum(dot(v,v) for v in a[0].values())==1
    def b(i,j):
        if (i,j) not in cache:cache[i,j]=B(a[i],a[j])
        return cache[i,j]
    for j in range(order):
        a.append(scale(h/Q(j+1),sum_fields([D(a[j])]+[b(i,j-i) for i in range(j+1)])))
    assert all(dot(k,v)==0 for a_j in a for k,v in a_j.items())
    assert all(a_j.get(mul(-1,k))==mul(-1,v) for a_j in a for k,v in a_j.items())
    residual=[]
    for j in range(2*order+1):
        terms=[scale(-1,b(i,j-i)) for i in range(max(0,j-order),min(j,order)+1)]
        if j<order:terms.append(scale(Q(j+1)/h,a[j+1]))
        if j<=order:terms.append(scale(-1,D(a[j])))
        residual.append(norm(sum_fields(terms)))
    assert all(x==0 for x in residual[:order])
    G=h*sum(gl1(v)/Q(j+1) for j,v in enumerate(a)); eta=h*sum(v/Q(j+1) for j,v in enumerate(residual))
    term=Q(1); ex=term
    for j in range(1,21):term*=G/j;ex+=term
    ratio=G/22;assert ratio<1
    ex+=term*G/21/(1-ratio)
    def up(x,s=10**12):return Q((x.numerator*s+x.denominator-1)//x.denominator,s)
    ex=up(ex); r=up(ex*eta)
    p=sum_fields(a);w=omega(p)
    def F(u):
        rhs=sum_fields([B(u,u),D(u)])
        return sum(dot(k,k)*dot(v,rhs.get(k,ZERO)) for k,v in u.items())
    f0=F(a[0]);fp=F(p)
    sw={}; div={}
    for k,v in p.items():
        for l,z in w.items():
            j=add(k,l)
            if keep(j):accumulate(sw,j,mul(Q(-1,2),add(mul(dot(v,z),k),mul(dot(k,z),v))))
    for k,v in w.items():
        for l,z in w.items():
            j=add(k,l)
            if keep(j):accumulate(div,j,mul(dot(j,z),v))
    grad=sum_fields([{k:mul(2,cross(k,v)) for k,v in sw.items()},scale(-1,div),{k:mul(-2*nu*dot(k,k)**2,v) for k,v in p.items()}])
    grad=clean({k:proj(k,v) for k,v in grad.items()})
    L=norm(grad)
    C2=(gl1(p)+2*wl1(w))*K2+nu*K2**2
    C3=sqrt_up(Q(m*K2**3)); delta=L*r+C2*r*r+C3*r**3
    assert f0<0
    for e in [a[0],a[1]]:
        predicted=sum(dot(v,e.get(k,ZERO)) for k,v in grad.items())
        actual=(F(sum_fields([p,e]))-F(sum_fields([p,scale(-1,e)])))/2
        Be=B(e,e); cubic=sum(dot(k,k)*dot(v,Be.get(k,ZERO)) for k,v in e.items())
        assert predicted==actual-cubic,(predicted,actual-cubic)
    result=dict(n=n,order=order,h=str(h),nu=str(nu),supports=[len(v) for v in a],K2=K2,m=m, F0=str(f0),Fp=float(fp),G=float(G),eta=float(eta),exp_upper=float(ex),r=float(r),L=float(L),C2=float(C2),C3=float(C3),delta=float(delta),lo=float(fp-delta),hi=float(fp+delta),exact_positive=bool(fp-delta>0),exact_negative=bool(fp+delta<0),exact_derivative_controls=2,
        lower_rational=str(-up(-(fp-delta),10**9)),upper_rational=str(up(fp+delta,10**9)),Fp_rational=str(fp),r_rational=str(r))
    print(json.dumps(result,indent=2)); return result
if __name__=="__main__":run(int(sys.argv[1]) if len(sys.argv)>1 else 24,h=Q(sys.argv[2]) if len(sys.argv)>2 else Q(1,5))
