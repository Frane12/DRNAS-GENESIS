"""Exact bounded polynomial grammar. First jets ordered fields, t-derivatives, x-derivatives.
scalar: (u,v); u1: (u,v,A_t,A_x). No explicit coordinate dependence.
"""
from invariant_domain import require,poly,mat,rat

def matrix(raw):
    m=mat(raw,2);require(any(c for r in m for c in r));return m

def parse(t):
    require(type(t) is dict and t.get('family') in ('scalar','u1') and t.get('mode') in ('discover','check','synthesize'))
    n=2 if t['family']=='scalar' else 4;mode=t['mode'];keys={'family','mode'}
    if mode=='discover':require(n==2 and set(t)==keys|{'lagrangian'})
    elif mode=='check':require(set(t)==keys|{'lagrangian'}|({'generator'} if n==2 else set()))
    else:require(set(t)==keys|{'basis','anchors'}|({'generator'} if n==2 else set()))
    g=matrix(t['generator']) if 'generator' in t else None
    if mode!='synthesize':
        L=poly(t['lagrangian'],3*n,4);require(any(sum(e)>0 for e in L));return n,L,g,None,None
    raw=t['basis'];require(type(raw) is list and 1<=len(raw)<=128)
    basis=[]
    for e in raw:
        require(type(e) is list and len(e)==3*n and all(type(i) is int and i>=0 for i in e) and 1<=sum(e)<=4)
        basis.append(tuple(e))
    require(len(set(basis))==len(basis))
    raw=t['anchors'];require(type(raw) is list and 1<=len(raw)<=len(basis))
    anchors={}
    for r in raw:
        require(type(r) is list and len(r)==2 and type(r[0]) is int and 0<=r[0]<len(basis) and r[0] not in anchors)
        anchors[r[0]]=rat(r[1])
    require(any(anchors.values()));return n,None,g,basis,anchors

def encode(p):return [[str(c),list(e)] for e,c in sorted(p.items()) if c]
def encode_matrix(m):return [[str(c) for c in row] for row in m] if m else []
