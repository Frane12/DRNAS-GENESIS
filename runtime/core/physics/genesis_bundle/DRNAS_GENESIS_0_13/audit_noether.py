"""Independent exact sparse rational polynomial checker. No SymPy/search dependency.
8 jet variables (t,x,u,p,q,a=u_tt,b=u_tx,c=u_xx).
Checks D_t Jt + D_x Jx + Q Euler(L) == 0 identically off shell.
"""
from fractions import Fraction as R
from math import prod
from noether_domain import parse,parse_candidate
from invariant_domain import rat
N=8

def lift(p):return {e+(0,0,0):c for e,c in p.items()}
def add(*ps):
    r={}
    for p in ps:
        for e,c in p.items():r[e]=r.get(e,R(0))+c
    return {e:c for e,c in r.items() if c}
def scale(p,c):return {e:c*v for e,v in p.items() if c*v}
def mul(p,q):
    r={}
    for e,c in p.items():
        for f,d in q.items():
            g=tuple(i+j for i,j in zip(e,f));r[g]=r.get(g,R(0))+c*d
    return {e:c for e,c in r.items() if c}
def diff(p,i):
    return {tuple(k-(j==i) for j,k in enumerate(e)):c*e[i] for e,c in p.items() if e[i]}
def variable(i):return {tuple(int(j==i) for j in range(N)):R(1)}
def total(p,axis):
    # Input polynomials use first jets only; no higher derivatives needed.
    ids=(3,5,6) if axis==0 else (4,6,7)
    return add(diff(p,axis),*(mul(diff(p,i),variable(j)) for i,j in zip((2,3,4),ids)))
def euler(L):
    L=lift(L);return add(diff(L,2),scale(total(diff(L,3),0),-1),scale(total(diff(L,4),1),-1))
def residual(E,proof):
    q,j,k=map(lift,proof);return add(mul(q,E),total(j,0),total(k,1))
def eval_poly(p,point):return sum((c*prod(v**k for v,k in zip(point,e)) for e,c in p.items()),R(0))
def verify(t,c):
    L,q,requested=parse(t);E=euler(L)
    if not E:return False # null Lagrangians do not provide a nontrivial equation
    proof=parse_candidate(c['candidate'],t['current_degree'])
    if requested is not None and requested!=proof:return False
    if q is not None and q!=proof[0]:return False
    r=residual(E,proof)
    if c['status']=='NOETHER_IDENTITY_CERTIFIED':return not r
    if c['status']!='NOETHER_IDENTITY_REFUTED' or requested is None:return False
    w=c['witness'];v=rat(w['value'])
    if not v:return False
    if 'point' in w:
        pt=list(map(rat,w['point']));return len(pt)==8 and eval_poly(r,pt)==v
    idx=w['index'];return len(idx)==8 and all(type(i) is int and i>=0 for i in idx) and r.get(tuple(idx),0)==v
