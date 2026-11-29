"""Independent exact sparse-polynomial verifier. Standard library only."""
from fractions import Fraction as Q
import json, hashlib, re

def digest(t):
    return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def rat(v):
    if type(v) is not str or len(v)>128 or not re.fullmatch(r'-?\d+(?:/[1-9]\d*)?',v): raise ValueError('rational syntax')
    return Q(v)
def read(p,n,degree=12):
    if type(p) is not list or len(p)>256: raise ValueError('polynomial size')
    a={}
    for row in p:
        if type(row) is not list or len(row)!=2: raise ValueError('term')
        c,m=row
        if type(m) is not list or len(m)!=n or any(type(x) is not int or x<0 for x in m) or sum(m)>degree: raise ValueError('exponent')
        m=tuple(m); c=rat(c)
        if m in a or not c: raise ValueError('noncanonical term')
        a[m]=c
    return a
def add(*ps):
    a={}
    for p in ps:
        for m,c in p.items(): a[m]=a.get(m,Q(0))+c
    return {m:c for m,c in a.items() if c}
def scale(p,c): return {m:v*c for m,v in p.items() if v*c}
def mul(p,q):
    a={}
    for m,c in p.items():
        for n,d in q.items():
            k=tuple(i+j for i,j in zip(m,n)); a[k]=a.get(k,Q(0))+c*d
    return {m:c for m,c in a.items() if c}
def derivative(p,i): return {tuple(k-(j==i) for j,k in enumerate(m)):c*m[i] for m,c in p.items() if m[i]}
def norm2(n): return {tuple(2*(i==j) for j in range(n)):Q(1) for i in range(n)}
def task(t):
    if type(t) is not dict or set(t)!={'vars','field'}: raise ValueError('task')
    names=t['vars']; n=len(names)
    if type(names) is not list or not 2<=n<=3 or any(type(s) is not str or not re.fullmatch('[a-z][a-z0-9_]{0,15}',s) for s in names) or len(set(names))!=n: raise ValueError('variables')
    if type(t['field']) is not list or len(t['field'])!=n: raise ValueError('field')
    f=[read(p,n,3) for p in t['field']]
    if any((0,)*n in p for p in f): raise ValueError('origin must be equilibrium')
    return n,f
def squares(rows,n):
    if type(rows) is not list or len(rows)>64: raise ValueError('SOS size')
    out={}
    for row in rows:
        if type(row) is not list or len(row)!=2: raise ValueError('SOS term')
        w,p=row; w=rat(w); p=read(p,n,6)
        if w<=0 or not p: raise ValueError('positive weight required')
        out=add(out,scale(mul(p,p),w))
    return out

def verify(t,c):
    try:
        n,f=task(t)
        if type(c) is not dict or set(c)!={'task_sha256','V','eps_V','eps_D','sos_V','sos_D','claim'} or c['task_sha256']!=digest(t):return False
        V=read(c['V'],n,6); ev=rat(c['eps_V']); ed=rat(c['eps_D'])
        if not V or (0,)*n in V or ev<=0 or ed<0:return False
        D=scale(add(*(mul(derivative(V,i),p) for i,p in enumerate(f))),-1)
        if squares(c['sos_V'],n)!=add(V,scale(norm2(n),-ev)):return False
        if squares(c['sos_D'],n)!=add(D,scale(norm2(n),-ed)):return False
        expected='GLOBAL_ASYMPTOTIC_STABILITY' if ed>0 else 'GLOBAL_BOUNDEDNESS'
        return c['claim']==expected
    except (ValueError,TypeError,KeyError,ArithmeticError,AttributeError,RecursionError):return False
