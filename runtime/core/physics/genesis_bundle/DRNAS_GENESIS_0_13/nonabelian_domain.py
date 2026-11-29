"""Bounded task grammar for strict pairwise Yang--Mills covariance and action."""
from invariant_domain import rat, require

def vector(x,n):
    require(type(x) is list and len(x)==n)
    return [rat(v) for v in x]

def parse(t):
    require(type(t) is dict and t.get('group') in ('SU2','SU3') and t.get('mode') in ('synthesize','check','family'))
    require(type(t.get('dimension')) is int and t['dimension'] in (2,4))
    keys={'group','mode','dimension'}
    if t['mode']=='family':
        require(set(t)==keys)
        return int(t['group'][-1]),None,None,None
    keys|={'coupling'}
    require(set(t)==(keys if t['mode']=='synthesize' else keys|{'tensor','action'}))
    n=int(t['group'][-1]);g=rat(t['coupling']);require(abs(g)<=100)
    if t['mode']=='check':
        f=vector(t['tensor'],3);a=vector(t['action'],6);require(any(f) and any(a))
    else:f=a=None
    return n,g,f,a

def basis(n):
    """Real basis of su(n), entries as (real,imag) integer pairs. Not orthonormal."""
    out=[]
    for i in range(n-1):
        out.append([[(0,int(r==c==i)-int(r==c==i+1)) for c in range(n)] for r in range(n)])
    for i in range(n):
        for j in range(i+1,n):
            out.append([[(int((r,c)==(i,j))-int((r,c)==(j,i)),0) for c in range(n)] for r in range(n)])
            out.append([[(0,int((r,c) in ((i,j),(j,i)))) for c in range(n)] for r in range(n)])
    return out
