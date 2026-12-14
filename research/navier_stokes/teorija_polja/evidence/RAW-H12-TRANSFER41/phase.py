"""Rigorous spatial/temporal enclosure of the reference strain on each H12 cell."""
from choose import *
from gram import bern,root
from math import factorial
from functools import lru_cache
import ctypes as C
from array import array
N=128;T=2**20;U=2**36
def atan_inv(n):
    v=sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(16))
    return v,v+F(1,33*n**33)
def cosbound(t):
    z=sum((-1)**j*t**(2*j)/factorial(2*j) for j in range(11))
    return z-t**22/factorial(22),z
@lru_cache(None)
def cosines():
    a,b=atan_inv(5);c,d=atan_inv(239)
    lo,hi=16*a-4*d,16*b-4*c
    assert 3<lo<hi<F(22,7)
    v=[T]
    for i in range(1,32):
        l=cosbound(hi*i/64)[0]*T;r=cosbound(lo*i/64)[1]*T
        k=int(l+F(1,2))
        assert k-1<=l<=r<=k+1
        v.append(k)
    v+=[0];v+=list(-x for x in reversed(v[:-1]))
    v+=list(reversed(v[1:-1]))
    assert len(v)==128 and max(map(abs,v))==T
    return tuple(v)
@lru_cache(None)
def interface():
    fn=C.CDLL(str(HERE41/'cube.so')).cube
    fn.argtypes=(C.c_void_p,C.c_int,C.c_void_p,C.c_void_p);fn.restype=C.c_int
    return fn
def rows(pol):
    # At t=1/2, in units of 1/(8Q). Six coordinates xx,yy,zz,xy,xz,yz.
    for p in pol:prev.field_check(p)
    pairs=((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))
    arr=array('q');spatial=0;temporal=[0]*4
    for q in sorted(set().union(*pol)):
        v=[sum((8>>j)*p.get(q,prev.Z6)[i] for j,p in enumerate(pol)) for i in range(6)]
        s=[(-(q[i]*v[3+j]+q[j]*v[3+i]),q[i]*v[j]+q[j]*v[i]) for i,j in pairs]
        a=[]
        for i in (0,2,4):a.extend((s[i][0]-s[i+1][1],s[i][1]+s[i+1][0]))
        arr.extend(q);arr.extend(x*U//(16*Q) for x in a)
        d=q2(q)
        spatial+=d*root(2*d*sum(x*x for x in v))
        for j,c in enumerate(bern(pol,q)):
            temporal[j]+=root(2*d*sum((8*x-3*y)**2 for x,y in zip(c,v)))
    return arr,F(spatial,16*Q)*F(22,7)**2/(2*N*N),F(max(temporal),48*Q)

def estimate(pol):
    a,space,time=rows(pol)
    t=array('q',cosines());out=array('q',[0]*3)
    assert a.itemsize==8
    code=interface()(a.buffer_info()[0],len(a)//9,t.buffer_info()[0],out.buffer_info()[0])
    if code:raise ArithmeticError(code)
    top=(out[1]<<60)+out[0]
    amp=(1+F(2,T))**21
    # Preserve the old enclosure for <=4096 modes; account for every
    # quantized complex input when using the expanded UNIFIED48 support.
    mode_bound=max(4096,len(a)//9)
    assert mode_bound<=6144
    delta=(amp-1)*(2**41+2*mode_bound)+amp*(2*mode_bound+2*N**3)
    assert amp*(2**41+2*mode_bound+2*N**3)<2**42
    mesh=F(root(top),U)
    rounding=up(3*delta/U)
    # Independent direct sum at the maximizer of the integer transform.
    ix=(out[2]//N**2,(out[2]//N)%N,out[2]%N)
    check=[0]*6
    for j in range(0,len(a),9):
        k=sum(x*y for x,y in zip(ix,a[j:j+3]))%N
        c,s=t[k],t[(32-k)%N]
        for i in (0,2,4):
            x,y=a[j+3+i:j+5+i]
            check[i]+=x*c-y*s;check[i+1]+=x*s+y*c
    norm=F(root(sum(x*x*(1 if i<3 else 2) for i,x in enumerate(check))),T*U)
    assert abs(mesh-norm)<=rounding+F(3*(2**42),T*U)+F(2,U)
    total=up(mesh+rounding+space+time)
    return dict(mesh=mesh,rounding=rounding,space=up(space),temporal=up(time),Frob=total,rate=up(rt(F(2,3))*total),ix=ix)
