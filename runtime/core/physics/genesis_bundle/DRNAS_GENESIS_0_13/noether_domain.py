"""Bounded rational first-jet scalar Lagrangian grammar, in 1+1 dimensions.
Variables in every input monomial: (t,x,u,p=u_t,q=u_x).
"""
from invariant_domain import require,poly

def parse_candidate(raw,degree):
    require(type(raw) is dict and set(raw)=={'Q','Jt','Jx'})
    Q=poly(raw['Q'],5,2);require(bool(Q))
    return Q,poly(raw['Jt'],5,degree),poly(raw['Jx'],5,degree)

def parse(t):
    require(type(t) is dict and set(t) in ({'lagrangian','current_degree'},{'lagrangian','current_degree','characteristic'},{'lagrangian','current_degree','candidate'}))
    d=t['current_degree'];require(type(d) is int and 1<=d<=4)
    L=poly(t['lagrangian'],5,4);require(bool(L))
    q=poly(t['characteristic'],5,2) if 'characteristic' in t else None
    require(q is None or bool(q))
    c=parse_candidate(t['candidate'],d) if 'candidate' in t else None
    return L,q,c

def encode(p):return [[str(c),list(e)] for e,c in sorted(p.items()) if c]
def encode_candidate(q,j,k):return {'Q':encode(q),'Jt':encode(j),'Jx':encode(k)}
