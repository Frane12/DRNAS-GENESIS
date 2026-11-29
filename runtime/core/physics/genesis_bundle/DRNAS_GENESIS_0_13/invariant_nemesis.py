"""Bounded exact falsification; lack of a witness is never evidence."""
from fractions import Fraction as Q
from math import prod
from itertools import product
from time import monotonic
from invariant_domain import parse,candidate,encode
from nhc import digest

def attack(t,raw,seconds=1,budget=64):
    model,_=parse(t);a=candidate(raw,t);n=t['n'];end=monotonic()+seconds;tested=0
    def refute(w):return {'task_sha256':digest(t),'status':'INVARIANT_REFUTED','candidate':encode(a,t['kind']),'witness':w}
    if t['kind']=='ode':
        def ev(p,x):return sum(c*prod(y**k for y,k in zip(x,e)) for e,c in p.items())
        for x in product((0,1,-1,2,-2),repeat=n):
            if tested>=budget or monotonic()>=end:break
            tested+=1;v=Q(0)
            for i,f in enumerate(model):
                d=sum(c*e[i]*prod(y**(k-(j==i)) for j,(y,k) in enumerate(zip(x,e))) for e,c in a.items() if e[i])
                v+=d*ev(f,x)
            if v:return refute({'point':list(map(str,x)),'value':str(v)}),tested
    else:
        for i,j in product(range(n),repeat=2):
            if tested>=budget or monotonic()>=end:break
            tested+=1;v=sum(x*y for x,y in zip(a[i],(r[j] for r in model)))-sum(x*y for x,y in zip(model[i],(r[j] for r in a)))
            if v:return refute({'index':[i,j],'value':str(v)}),tested
    return None,tested
