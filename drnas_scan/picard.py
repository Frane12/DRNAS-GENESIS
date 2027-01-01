"""Periodic 3D Navier-Stokes. Pure imaginary coefficients i*a_k, a_k real odd.
The tuple key is (kx,ky,kz,exponential index,time power). All arithmetic exact.
"""
from fractions import Fraction as F
from collections import defaultdict
from math import lcm
import sys
def sq(k):return sum(x*x for x in k[:3])
def clean(d):return {k:tuple(v) for k,v in d.items() if any(v)}
def add(d,k,v):
    a=d.setdefault(k,[0,0,0])
    for i in range(3):a[i]+=v[i]
def initial():
    a={}
    for i in range(3):
        for s in (-1,1):
            k=[0]*3;k[(i+1)%3]=s
            v=[0]*3;v[i]=F(-s,2)
            a[(*k,1,0)]=tuple(v)
    for x in (-1,1):
        for y in (-1,1):a[x,y,0,2,0]=(0,0,F(y,4))
    return a
def normed(d):
    den=lcm(*(x.denominator for v in d.values() for x in v))
    return den,[(*k,*(int(x*den) for x in v)) for k,v in d.items()]
def check_field(d):
    for (x,y,z,a,p),(u,v,w) in d.items():
        assert x*u+y*v+z*w==0 and x*x+y*y+z*z>0
        assert d[-x,-y,-z,a,p]==(-u,-v,-w)
def conv(A,B):
    # Ordered product. Accumulate before applying the common output projector.
    da,X=normed(A);db,Y=normed(B)
    raw={}
    for x,y,z,a,p,u,v,w in X:
        for i,j,k,b,q,r,s,t in Y:
            h=u*i+v*j+w*k
            if h:
                K=(x+i,y+j,z+k,a+b,p+q)
                U=raw.setdefault(K,[0,0,0])
                U[0]+=h*r;U[1]+=h*s;U[2]+=h*t
    out={}
    for K,(u,v,w) in raw.items():
        x,y,z=K[:3]; n=sq(K)
        assert n
        h=x*u+y*v+z*w
        vals=(n*u-x*h,n*v-y*h,n*w-z*h)
        if any(vals):out[K]=tuple(F(r,da*db*n) for r in vals)
    return out
def integrate(f):
    v={}
    for (x,y,z,a,p),U in f.items():
        k=(x,y,z);b=sq(k)
        if b==a:add(v,(*k,a,p+1),[F(r,p+1) for r in U])
        else:
            c=F(10,b-a)
            for j in range(p,-1,-1):
                add(v,(*k,a,j),[r*c for r in U])
                if j==0:add(v,(*k,b,0),[-r*c for r in U])
                c*=F(-10*j,b-a)
    v=clean(v)
    init={};check={}
    for (x,y,z,a,p),U in v.items():
        k=x,y,z
        if p==0:add(init,k,U)
        else:add(check,(*k,a,p-1),[p*r for r in U])
        add(check,(*k,a,p),[F(sq(k)-a,10)*r for r in U])
    assert not clean(init) and clean(check)==f
    return v
def build(order=5):
    assert order in (4,5)
    V={1:initial()}
    for d in range(2,order+1):
        f={}
        for i in range(1,d):
            for k,v in conv(V[i],V[d-i]).items():add(f,k,v)
        V[d]=integrate(clean(f))
    for v in V.values():check_field(v)
    assert [len(V[d]) for d in range(1,5)]==[10,32,230,1126]
    return V

def residual(V,d):
    # unordered pairs, common exact denominator, one representative per +/- k
    O=len(V)
    pairs=[(i,d-i) for i in range(d-O,d//2+1)]
    blocks={i:normed(V[i]) for i in range(d-O,O+1)}
    D=lcm(*(blocks[i][0]*blocks[j][0] for i,j in pairs))
    raw={}
    for i,j in pairs:
        di,A=blocks[i];dj,B=blocks[j]
        scale=D//(di*dj)
        for ii,(x,y,z,a,p,u,v,w) in enumerate(A):
            for X,Y,Z,b,q,U,Vv,W in (B[:ii] if i==j else B):
                l=x+X;m=y+Y;n=z+Z
                if (l,m,n)<=(0,0,0):continue
                h=u*X+v*Y+w*Z;g=U*x+Vv*y+W*z
                if not(h or g):continue
                r=raw.setdefault((l,m,n,a+b,p+q),[0,0,0])
                r[0]+=scale*(h*U+g*u);r[1]+=scale*(h*Vv+g*v);r[2]+=scale*(h*W+g*w)
    out={}
    for k,(u,v,w) in raw.items():
        x,y,z=k[:3]; n=sq(k)
        h=x*u+y*v+z*w
        vals=(n*u-x*h,n*v-y*h,n*w-z*h)
        if any(vals):out[k]=tuple(F(r,D*n) for r in vals)
    return out
