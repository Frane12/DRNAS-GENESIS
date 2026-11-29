"""Independent exact polynomial certificate checker (stdlib only)."""
from .audit05 import decode,encode,add,mul,diff,scale,lie,digest,positive,nonnegative
from fractions import Fraction as Q
X=[{(1,0):Q(1)},{(0,1):Q(1)}]

def compose(p,maps):
    out={}
    for mon,c in p.items():
        t={(0,0):c}
        for b,k in zip(maps,mon):
            for _ in range(k):t=mul(t,b)
        out=add(out,t)
    return out

def parse(t):
    if type(t) is not dict or set(t)!={'field'} or type(t['field']) is not list or len(t['field'])!=2:raise ValueError('task schema')
    f=[decode(p,2,12) for p in t['field']]
    if any((0,0) in p for p in f):raise ValueError('origin must be equilibrium')
    return f

def pair(raw,d):
    if type(raw) is not list or len(raw)!=2:raise ValueError('pair')
    return [decode(p,2,d) for p in raw]

def verify(t,c):
    try:
        if type(c) is not dict or set(c)!={'task_sha256','phi','psi','G','V','W','L','R','claim'} or c['task_sha256']!=digest(t):return False
        F=parse(t); phi=pair(c['phi'],4); psi=pair(c['psi'],4); G=pair(c['G'],12)
        if any((0,0) in p for p in phi+psi):return False
        if [compose(p,phi) for p in psi]!=X or [compose(p,psi) for p in phi]!=X:return False
        if [lie(p,F) for p in phi]!=[compose(p,phi) for p in G]:return False
        V=decode(c['V'],2,4);W=decode(c['W'],2,16);L=decode(c['L'],2,16);R=decode(c['R'],2,32)
        if not positive(V,2) or W!=compose(V,phi) or L!=lie(V,G) or R!=lie(W,F) or R!=compose(L,phi):return False
        minus=scale(L,-1)
        claim='STRICT_DECAY' if positive(minus,2) else 'NONINCREASING' if nonnegative(minus,2) else None
        return claim is not None and c['claim']==claim
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,RecursionError):return False
