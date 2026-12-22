"""Exact periodic six-mode sign certificate, Python standard library only."""
import json, math
from fractions import Fraction as Q
from functools import lru_cache

ZERO=(0,0,0)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def scale(c,x): return tuple(c*xi for xi in x)
def add(*fields):
    out={}
    for f in fields:
        for k,v in f.items():
            out[k]=tuple(a+b for a,b in zip(out.get(k,ZERO),v))
    return {k:v for k,v in out.items() if any(v)}
def times(c,f): return {k:scale(c,v) for k,v in f.items()}
def lap(f): return {k:scale(-dot(k,k),v) for k,v in f.items()}
def ip(a,b,j=1): return sum(dot(k,k)**j*dot(a[k],b[k]) for k in a.keys() & b.keys())
def B(a,b):
    out={}
    for k,v in a.items():
        for l,w in b.items():
            c=-dot(v,l)
            if not c: continue
            q=tuple(x+y for x,y in zip(k,l))
            if q==ZERO: continue
            out[q]=tuple(x+c*y for x,y in zip(out.get(q,ZERO),w))
    return add({k:tuple(x-Q(dot(k,v),dot(k,k))*y for x,y in zip(v,k)) for k,v in out.items()})
def sqrt_hi(x):
    x=Q(x); m=1<<60
    return Q(math.isqrt(x.numerator*m*m//x.denominator)+1,m)
def l1(f,s): return sum(sqrt_hi(Q(dot(k,k))**s*dot(v,v)) for k,v in f.items())
def bern_vec(c,h):
    p=len(c)-1
    return [add(*(times(Q(math.comb(j,i),math.comb(p,i))*h**i,c[i])
                          for i in range(j+1))) for j in range(p+1)]
def value(c,t): return add(*(times(t**j,f) for j,f in enumerate(c)))
def min_bern(poly,a,b):
    p=len(poly)-1
    shifted=[sum(math.comb(k,j)*a**(k-j)*poly[k] for k in range(j,p+1)) for j in range(p+1)]
    return min(sum(shifted[i]*Q(math.comb(j,i),math.comb(p,i))*(b-a)**i
                   for i in range(j+1)) for j in range(p+1))

nu,p=Q(1,10),3
W=[((1,0,0),(0,1,0)),((0,1,0),(1,0,1)),((0,0,1),(1,1,0)),
   ((1,1,0),(-1,1,-1)),((0,1,1),(1,1,-1)),((1,1,1),(1,2,-3))]
u={scale(s,k):scale(Q(-s),v) for k,v in W for s in (-1,1)}
assert ZERO not in u and all(dot(k,v)==0 and u[scale(-1,k)]==scale(-1,v) for k,v in u.items())
c=[u]
@lru_cache(None)
def nonlinear_coefficient(n):
    return add(*(B(c[j],c[n-j]) for j in range(max(n-p,0),min(n,p)+1)))
for n in range(p):
    c.append(times(Q(1,n+1),add(times(nu,lap(c[n])),nonlinear_coefficient(n))))
R=[]
for n in range(2*p+1):
    r=add(times(-1,nonlinear_coefficient(n)),
          *([times(-nu,lap(c[n]))] if n<=p else []),
          *([times(n+1,c[n+1])] if n<p else []))
    if n<p:
        assert not r
    else:
        R.append((n,l1(r,2)/Q(n+1)))
H=[sum((ip(c[j],nonlinear_coefficient(n-j)) for j in range(max(n-2*p,0),min(n,p)+1)),Q(0))-
   nu*sum((ip(c[j],c[n-j],2) for j in range(max(n-p,0),min(n,p)+1)),Q(0))
   for n in range(3*p+1)]
assert H[0]==-3 and H[1]==Q(128129,225)
assert ip(u,u,0)/2==25 and ip(u,u)/2==59 and ip(u,u,2)==310 and ip(u,nonlinear_coefficient(0))==28

def Hv(t): return sum(x*t**j for j,x in enumerate(H))
@lru_cache(None)
def adjoint(t):
    v=value(c,t); n=B(v,v); av=times(-1,lap(v))
    g=add(times(-2*nu,lap(lap(v))),times(-1,lap(n)))
    for k,ak in av.items():
        for l,vl in v.items():
            q=tuple(x-y for x,y in zip(k,l))
            if q==ZERO: continue
            d,e=dot(vl,q),dot(ak,vl)
            if d or e:
                g[q]=tuple(x-d*i-e*j for x,i,j in zip(g.get(q,ZERO),ak,l))
    for f in (u,lap(u)):
        assert sum(dot(g.get(k,ZERO),v) for k,v in f.items())==(
                    ip(f,n)+ip(v,add(B(v,f),B(f,v)))-2*nu*ip(v,f,2))
    return sqrt_hi(sum(Q(dot(v,v),dot(k,k)**2) for k,v in g.items()))

def certify(h,a=None):
    bp=bern_vec(c,h)
    V=[max(l1(f,j) for f in bp) for j in range(4)]
    residual=lambda t:sum(t**(n+1)*v for n,v in R)
    I=residual(h)
    def up(x):
        m=1<<36
        return Q(-((-x.numerator*m)//x.denominator),m)
    for mult in (2,3,4,8):
        b=up(mult*I)
        A=3*V[1]+3*V[2]+V[3]+117*b*b/nu
        ratio=A*h/(p+2)
        if ratio<1 and I/(1-ratio)<b: break
    else:
        return {'h':str(h),'status':'UNKNOWN_BOOTSTRAP','I':float(I),'ratio':float(ratio)}
    E=lambda t:residual(t)/(1-A*t/(p+2))
    if a is None:
        loss=adjoint(h)*E(h)+(V[0]+V[1]+V[2]+nu)*E(h)**2+8*E(h)**3
        lo,hi=Hv(h)-loss,Hv(h)+loss
        if h==Q(1,200): assert hi<-Q(451,2500)
        if h==Q(3,500): assert lo>Q(847,2500)
        return {'h':str(h),'status':'CERTIFIED_ENDPOINT','H_lower':float(lo),'H_upper':float(hi)}
    Vdot=max(sqrt_hi(ip(f,f,2)) for f in bern_vec([times(i,c[i]) for i in range(1,len(c))],h))
    def loss(T):
        g=adjoint(a)+(9*V[1]+2*V[0]+2*V[2]+2*nu)*Vdot*(T-a)
        return g*E(T)+(V[0]+V[1]+V[2]+nu)*E(T)**2+8*E(T)**3
    slabs=[]
    for i in range(3):
        L=a+i*(h-a)/3; T=L+(h-a)/3
        slabs.append((L,T,min_bern(H,L,T)-loss(T)))
    lo=min(x[2] for x in slabs)
    dh=sum((T-L)*m for L,T,m in slabs)
    endpoint=Hv(h)-loss(h)
    if h==Q(9,1000): assert lo>Q(1,4) and dh>Q(1,625) and endpoint>Q(63,50)
    if h==Q(1,100): assert lo>Q(53,500)
    return {'h':str(h),'a':str(a),'status':'POSITIVE_FULL_INTERVAL' if lo>0 else 'UNKNOWN_INTERVAL_SIGN',
            'H_lower':float(lo),'H_endpoint_lower':float(endpoint),'Z_gain_lower':float(dh),
            'slab_lower':[float(x[2]) for x in slabs],'I':float(I),'ratio':float(ratio)}

if __name__=='__main__':
    a=Q(3,500)
    print(json.dumps([certify(Q(1,200)),certify(a),*(certify(t,a) for t in (Q(9,1000),Q(1,100),Q(3,200)))],indent=2))
