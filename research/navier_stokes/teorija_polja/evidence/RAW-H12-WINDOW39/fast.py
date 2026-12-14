"""Optional exact accelerator. Build kernel.cpp in this directory before invocation."""
from panel import HERE,prev,Q,h,nu,field,F,q2,rt
import ctypes as C,sys,struct
from math import isqrt
from check30 import bernweights
lib=C.CDLL(str(HERE/'kernel.so'))
lib.pairs.argtypes=[C.c_void_p,C.c_int,C.c_void_p,C.c_int,C.c_int,C.c_void_p,C.c_int]
lib.pairs.restype=C.c_int
assert sys.byteorder=='little'
def pack(f):
    prev.field_check(f)
    assert all(max(map(abs,k))<=64 and max(map(abs,v))<=5*10**17 for k,v in f.items())
    return b''.join(struct.pack('<9q',*k,*v) for k,v in f.items())
def native(a,b,same=False):
    x=pack(a);y=x if same else pack(b)
    cap=65536
    buf=C.create_string_buffer(128*cap)
    c=lib.pairs(x,len(a),y,len(b),int(same),buf,cap)
    if c<0:raise ArithmeticError('Capacity or summation overflow')
    d={}; data=buf[:128*c]
    for j in range(0,len(data),128):
        k=struct.unpack_from('<3q',data,j)
        v=tuple(int.from_bytes(data[i:i+16],'little',signed=True) for i in range(j+32,j+128,16))
        if any(v):d[k]=v;d[prev.neg(k)]=prev.conj(v)
    return d
def quickbox(pol,raw,dt,visc):
    # Same rounding as check33.resbox, exploiting Hermitian symmetry.
    assert (dt,visc)==(h,nu)
    keys=set().union(*pol,*raw);assert prev.Z3 not in keys
    L,ws=bernweights(6)
    ws=[w+(0,)*(7-len(w)) for w in ws]
    out={}
    for q in keys:
        if q<prev.neg(q):continue
        qq=q2(q)
        den=dt.numerator*nu.denominator*qq*Q
        A=dt.denominator*nu.denominator*qq*Q
        B=dt.numerator*nu.numerator*qq*qq*Q
        C0=dt.numerator*nu.denominator
        p=[a.get(q,prev.Z6) for a in pol]+[prev.Z6]*4
        v=[prev.proj(q,a.get(q,prev.Z6)) for a in raw]
        n=0
        for i in range(6):
            xs=[(k+1)*p[k+1][i]*A+p[k][i]*B-v[k][i]*C0 for k in range(7)]
            lower=[x//den for x in xs];upper=[-(-x//den) for x in xs]
            a,b,c,d,e,f,g=lower
            o,u,r,s,t,y,z=upper
            m=max(max(-a*w[0]-b*w[1]-c*w[2]-d*w[3]-e*w[4]-f*w[5]-g*w[6],
                         o*w[0]+u*w[1]+r*w[2]+s*w[3]+t*w[4]+y*w[5]+z*w[6]) for w in ws)
            n+=((-(-m//L))**2)
        val=isqrt(n)
        out[q]=out[prev.neg(q)]=F(val+(val*val<n),Q)
    assert len(out)==len(keys)
    return out
def enable():
    if not __debug__:raise SystemExit('assertions required')
    assert C.sizeof(C.c_longdouble)>=16
    prev.raw_sym=native
    prev.resbox=quickbox
