"""Initial full pressure work, no imported DRNAS code.
All fields have imaginary odd Fourier coefficients i*v.  The convolution q(v)
uses 3 copies, hence i^3, and i^3 * i = +1 in the zero-mode pairing."""
from itertools import product
from sympy import QQ, Poly, Rational, symbols, expand, factor, nroots, cancel
from sympy.polys.fields import field
from pathlib import Path
import json
K,e=field("epsilon",QQ)
z=K.zero
def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),z)
def shift(p,q):
    return tuple(i+j for i,j in zip(p,q))
def wave(p):
    return (p[0]*e,K(p[1]),K(p[2]))
def neg(p):
    return tuple(-j for j in p)
def add(a,b):
    return tuple(i+j for i,j in zip(a,b))
def scale(a,v):
    return tuple(a*x for x in v)
def merge(*ds):
    out={}
    for d in ds:
        for p,v in d.items():
            out[p]=add(out.get(p,(z,z,z)),v)
    return {p:w for p,w in out.items() if any(w)}
def initial():
    A={p:scale(K(1)/8,(K(p[1]),-p[0]*e,z)) for p in product((-1,1),repeat=3)}
    B={(i,i,j):scale(K(1)/4,(K(j),z,-i*e)) for i,j in product((-1,1),repeat=2)}
    v=merge(A,B)
    for p,w in v.items():
        assert dot(wave(p),w)==z and dot(wave(p),wave(p))==e**2+2
    return v
def gradient(d):
    ans={}
    for p,v in d.items():
        k=wave(p)
        if dot(k,k):ans[p]=scale(dot(k,v)/dot(k,k),k)
    return ans
def conv(x,y):
    out={}
    for p,v in x.items():
        for q,w in y.items():
            r=shift(p,q)
            out[r]=add(out.get(r,(z,z,z)),scale(dot(v,wave(q)),w))
    return merge(out)
def triple(x,y,w):
    r={}
    for i,a in x.items():
        for j,b in y.items():
            k=shift(i,j)
            r[k]=r.get(k,z)+dot(a,b)
    out={}
    for i,a in r.items():
        for j,b in w.items():
            k=shift(i,j)
            out[k]=add(out.get(k,(z,z,z)),scale(a,b))
    return merge(out)
def avg(x,y):
    return sum((dot(v,y[neg(p)]) for p,v in x.items() if neg(p) in y),z)
def compute(n=None):
    v=initial()
    c=conv(v,v); b=gradient(c)
    w=merge(c,{p:scale(-1,u) for p,u in b.items()})
    assert all(not dot(wave(p),u) for p,u in w.items())
    bprime=gradient(merge(conv(w,v),conv(v,w)))
    if n: bprime={p:a for p,a in bprime.items() if max(map(abs,p))<=n}
    q=triple(v,v,v)
    assert not avg(q,b)
    term1=-2*avg(triple(w,v,v),b)-avg(triple(v,v,w),b)
    term2=-avg(q,bprime)
    return term1+term2
E=symbols('epsilon'); t=symbols('t')
full=cancel(compute().as_expr())
truncated=cancel(compute(2).as_expr())
def even(f):
    terms=Poly(f,E).terms()
    assert all(m[0]%2==0 for m,c in terms)
    return Poly(sum(c*t**(m[0]//2) for m,c in terms),t)
P,Q=map(even,full.as_numer_denom())
assert Q.eval(1)>0 and Q.count_roots(0,'+oo')==0
print("P =",factor(P.as_expr()))
print("Q =",factor(Q.as_expr()))
red=-P.exquo(Poly(t,t))
assert red.eval(0)<0 and all(c>0 for c in red.all_coeffs()[:-1])
assert red.count_roots(0,'+oo')==1
print("strictly positive roots",red.count_roots(0,'+oo'))
lo=Rational(28227404385402,10**14)
hi=Rational(28227404385404,10**14)
assert full.subs(E,lo)>0>full.subs(E,hi)
print("epsilon bracket",lo,hi)
ints=[(str(a),str(b),int(m)) for (a,b),m in P.intervals(eps=Rational(1,10**18)) if a>0]
print(ints)
ee=[Rational(1,2**k) for k in range(1,5)] + [Rational(j,1048576) for j in (295985,295986)]
vals={str(x):str(full.subs(E,x)) for x in ee}
print(vals)
print("N=2, epsilon=1/4",truncated.subs(E,ee[1]))
assert full.subs(E,ee[-2])>0>full.subs(E,ee[-1])
assert full.subs(E,ee[1])>0>truncated.subs(E,ee[1])
Path("geometry.json").write_text(json.dumps(dict(variable="t=epsilon^2",numerator=str(factor(P.as_expr())),denominator=str(factor(Q.as_expr())),positive_intervals=ints,epsilon_bracket=[str(lo),str(hi)],values=vals,truncated_quarter=str(truncated.subs(E,ee[1]))),indent=2))
