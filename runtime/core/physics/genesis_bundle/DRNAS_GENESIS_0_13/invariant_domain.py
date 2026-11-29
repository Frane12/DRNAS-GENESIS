"""Bounded rational task grammar for autonomous invariant discovery."""
from fractions import Fraction as Q
import re
R=re.compile(r'[+-]?[0-9]+(?:/[0-9]+)?\Z',re.ASCII)
def require(ok):
    if not ok: raise ValueError('invariant domain')
def rat(v):
    require(type(v) is int or (type(v) is str and len(v)<=100 and R.fullmatch(v)))
    require(len(str(v))<=100)
    return Q(v)
def poly(raw,n,degree):
    require(type(raw) is list and len(raw)<=128)
    out={}
    for row in raw:
        require(type(row) is list and len(row)==2)
        c,e=row
        require(type(e) is list and len(e)==n and all(type(i) is int and i>=0 for i in e) and sum(e)<=degree)
        e=tuple(e);out[e]=out.get(e,Q(0))+rat(c)
    return {e:c for e,c in out.items() if c}
def mat(raw,n):
    require(type(raw) is list and len(raw)==n and all(type(r) is list and len(r)==n for r in raw))
    return [[rat(c) for c in r] for r in raw]
def sym(a):return all(a[i][j]==a[j][i] for i in range(len(a)) for j in range(len(a)))
def skew(a):return all(a[i][j]==-a[j][i] for i in range(len(a)) for j in range(len(a)))
def nonscalar(a):
    n=len(a);return any(a[i][j]!=(a[0][0] if i==j else 0) for i in range(n) for j in range(n))
def candidate(raw,t):
    if t['kind']=='ode':
        a=poly(raw,t['n'],t['degree']);require(any(sum(e)>0 for e in a));return a
    a=mat(raw,t['n']);require(sym(a) and nonscalar(a));return a
def parse(t):
    require(type(t) is dict and t.get('kind') in ('ode','operator'))
    kind=t['kind'];n=t.get('n');require(type(n) is int and 2<=n<=(4 if kind=='ode' else 6))
    keys={'kind','n','field','degree'} if kind=='ode' else {'kind','n','generator'}
    require(set(t) in (keys,keys|{'candidate'}))
    if kind=='ode':
        d=t['degree'];require(type(d) is int and 1<=d<=4 and type(t['field']) is list and len(t['field'])==n)
        model=[poly(p,n,3) for p in t['field']]
    else:
        model=mat(t['generator'],n);require(sym(model) or skew(model))
    proposed=candidate(t['candidate'],t) if 'candidate' in t else None
    return model,proposed
def encode(p,kind):
    if kind=='ode':return [[str(c),list(e)] for e,c in sorted(p.items()) if c]
    return [[str(c) for c in r] for r in p]
