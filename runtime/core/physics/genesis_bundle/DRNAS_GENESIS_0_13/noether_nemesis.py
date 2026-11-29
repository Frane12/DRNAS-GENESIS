"""Exact point attack on a proposed off-shell identity; no witness is not proof."""
from itertools import product
from time import monotonic
from fractions import Fraction as R
from math import prod
from noether_domain import parse,parse_candidate,encode_candidate
from nhc import digest

def attack(t,raw,seconds=1,budget=64):
    L,_,_=parse(t);Q,J,K=parse_candidate(raw,t['current_degree']);end=monotonic()+seconds
    def evald(poly,point,derivatives=()):
        val=R(0)
        for exp,c in poly.items():
            e=list(exp)
            for i in derivatives:
                c*=e[i];e[i]-=1
                if not c:break
            if c:val+=c*prod(z**k for z,k in zip(point,e))
        return val
    # First and second jets are free independent formal coordinates.
    seeds=[(0,)*8]+[tuple(v if i==j else 0 for i in range(8)) for j in range(8) for v in (1,-1)]
    tested=0
    from itertools import chain
    for point in chain(seeds,product((1,-1,2),repeat=8)):
        if tested>=budget or monotonic()>=end:break
        tested+=1;z=tuple(map(R,point[:5]));pt,px,aa,bb,cc=map(R,point[3:])
        def D(poly,axis,ds=()):
            weights=(pt,aa,bb) if axis==0 else (px,bb,cc)
            return evald(poly,z,ds+(axis,))+sum(w*evald(poly,z,ds+(i,)) for i,w in zip((2,3,4),weights))
        E=evald(L,z,(2,))-D(L,0,(3,))-D(L,1,(4,))
        v=evald(Q,z)*E+D(J,0)+D(K,1)
        if v:return {'task_sha256':digest(t),'status':'NOETHER_IDENTITY_REFUTED','candidate':encode_candidate(Q,J,K),'witness':{'point':list(map(str,point)),'value':str(v)}},tested
    return None,tested
