"""Reproduce the continuous reference. Never use retained-only products to estimate a residual."""
from run43 import *
from array import array
import ctypes as ct
from functools import lru_cache
import struct
class Cubic:
    def __init__(self,s):
        self.lib=ct.CDLL(str(ROOT43/'triads.so'))
        self.lib.prepare.argtypes=[ct.c_void_p,ct.c_int]
        self.lib.evaluate.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int]
        self.s=sorted(s);self.n=len(s)
        a=array('i',(x for k in self.s for x in k))
        assert a.itemsize==4 and self.lib.prepare(a.buffer_info()[0],self.n)>0
    def coeff(self,p,k):
        def pack(f):
            prev.field_check(f)
            assert all(max(map(abs,u))<=5*10**17 for u in f.values())
            return b''.join(struct.pack('<6q',*f.get(q,prev.Z6)) for q in self.s)
        b=ct.create_string_buffer(96*self.n)
        for i in range(k//2+1):
            j=k-i
            ok=self.lib.evaluate(pack(p[i]),pack(p[j]),int(i==j),b,self.n)
            if ok:raise ArithmeticError(ok)
        u=b.raw;out={}
        for i,q in enumerate(self.s):
            if q>prev.neg(q):
                v=tuple(int.from_bytes(u[j:j+16],'little',signed=True) for j in range(96*i,96*(i+1),16))
                if any(v):out[q]=v
        return out
    def cell(self,start):
        p=[start]
        for k in range(3):p.append(prev.nextcoef(p[k],self.coeff(p,k),self.s,h,nu,k))
        end={}
        for d in p:prev.addraw(end,d)
        v={q:x for q,x in end.items() if any(x)}
        prev.field_check(v)
        return p,v
def rebuild(key,count):
    assert sys.byteorder=='little'
    at,s=modes(key);v=field
    for j in range(count):
        if j==0 or j==at:step=Cubic(BASIS if j<at else s)
        p,v=step.cell(v)
        yield p
