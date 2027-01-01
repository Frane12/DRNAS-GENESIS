"""Full, untruncated initial Fourier jet. Real vectors v stand for u_hat = -i v."""
from fractions import Fraction as Q
from itertools import product
from common import require

zero = (0, 0, 0)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def scale(c,v):
    return tuple(c*x for x in v)

def add(*fields):
    out = {}
    for a in fields:
        for k,v in a.items():
            out[k] = tuple(x+y for x,y in zip(out.get(k,zero),v))
    return {k:v for k,v in out.items() if any(v)}

def family(d, m=4, eps=Q(0)):
    # (sin y, d sin z, sin x - cos x sin y + eps sin(my))
    waves = [((0,1,0),(1,0,0)), ((0,0,1),(0,d,0)), ((1,0,0),(0,0,1)),
             ((1,1,0),(0,0,Q(-1,2))), ((-1,1,0),(0,0,Q(-1,2))),
             ((0,m,0),(0,0,eps))]
    v = add(*[{scale(s,k):scale(Q(s,2),a) for s in (-1,1)} for k,a in waves])
    require(all(dot(k,x)==0 and v[scale(-1,k)]==scale(-1,x)
                for k,x in v.items()), "Fourier reality or divergence")
    return v

def bilinear(a,b):
    sums = {}
    for (p,v),(q,w) in product(a.items(),b.items()):
        c = -dot(v,q)
        if c==0:
            continue
        k = tuple(i+j for i,j in zip(p,q))
        if k != zero:
            sums[k] = tuple(x+c*y for x,y in zip(sums.get(k,zero),w))
    def project(k,v):
        c = dot(k,v)*Q(1,dot(k,k))
        return tuple(x-c*y for x,y in zip(v,k))
    return add({k:project(k,v) for k,v in sums.items()})

def lap(v):
    return {k:scale(-dot(k,k),x) for k,x in v.items()}

def ip(a,b,weight=1):
    return sum(dot(k,k)**weight * dot(a[k],b[k]) for k in a.keys() & b.keys())

def coefficients(d,m=4,eps=Q(0)):
    v = family(d,m,eps)
    n, l = bilinear(v,v), lap(v)
    def dn(w):
        return add(bilinear(v,w),bilinear(w,v))
    require(ip(v,n,0)==0, "energy transfer")
    # r = n + nu l,  u_tt = DN[r] + nu Delta r.  No FFT cutoff.
    return dict(E=ip(v,v,0)/2, Z=ip(v,v)/2, P=ip(v,n), X=-ip(v,l),
                A=ip(n,n)+ip(v,dn(n)),
                B=2*ip(n,l)+ip(v,add(dn(l),lap(n))),
                C=ip(l,l)+ip(v,lap(l)))

def evaluate(c,nu):
    z = c["Z"]
    y = c["P"]-nu*c["X"]
    yp = c["A"] + nu*c["B"] + nu**2*c["C"]
    return dict(nu=nu,Z=z,Y=y,Ydot=yp,H=y/(2*z*z),
                G=yp/(2*z**3),Htau=(z*yp-2*y*y)/(2*z**4))

def independent(d,nu,m=4,eps=Q(0),sign=1):
    """Independent projected rotational RHS, sum omega.S.omega and differentiate.
    No use of DN, pressure Hessian or the first computation of Ydot.
    """
    def cross(a,b):
        return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
    def curl(a):
        return {k:cross(k,x) for k,x in a.items()}
    v = family(d,m,eps)
    v = {k:scale(sign,x) for k,x in v.items()}
    w = curl(v)
    r = {k:scale(-nu*dot(k,k),x) for k,x in v.items()}
    for p,x in v.items():
        for q,y in w.items():
            k = tuple(i+j for i,j in zip(p,q))
            if k != zero:
                z = cross(k,cross(cross(x,y),k))
                r[k] = tuple(a+b*Q(1,dot(k,k)) for a,b in zip(r.get(k,zero),z))
    wr = curl(r)
    def trilinear(a,b,c):
        return sum(dot(bk,ai)*dot(bv,c.get(tuple(-i-j for i,j in zip(ak,bk)),zero))
                   for ak,ai in a.items() for bk,bv in b.items())
    P = trilinear(w,v,w)
    Pd = trilinear(wr,v,w)+trilinear(w,r,w)+trilinear(w,v,wr)
    return P-nu*ip(w,w), Pd-2*nu*ip(w,wr)

def stringify(row):
    return {k:str(v) for k,v in row.items()}
