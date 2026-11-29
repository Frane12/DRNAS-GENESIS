"""Finite spectrum space: left Weyl fundamentals/duals and singlets only."""
from math import comb
from itertools import combinations_with_replacement
REPS=('s','l','c','q','cb','qb')
# (color orientation, weak dimension); orientation +/-1 = 3 / anti-3.
REP={'s':(0,1),'l':(0,2),'c':(1,1),'q':(1,2),'cb':(-1,1),'qb':(-1,2)}
CONDITIONS=('su3_cubic','su3_mixed','su2_mixed','gravity_mixed','abelian_cubic','witten','bare_mass','no_color','no_weak','no_charge')
MAX_RESULTS=2048

def req(x):
    if not x: raise ValueError('invalid finite spectrum task')

def parse(t):
    req(type(t) is dict and t.get('mode') in ('search','check'))
    keys={'mode','reps','charges','n','chiral','require_color','require_weak','require_charged','higgs_charge'}
    req(set(t)==keys|({'spectrum'} if t['mode']=='check' else set()))
    n=t['n'];reps=t['reps'];charges=t['charges'];h=t['higgs_charge']
    req(type(n) is int and 1<=n<=6)
    req(type(reps) is list and 1<=len(reps)<=6 and all(type(r) is str and r in REPS for r in reps) and len(set(reps))==len(reps))
    req(type(charges) is list and 1<=len(charges)<=13 and all(type(z) is int and abs(z)<=24 for z in charges) and len(set(charges))==len(charges))
    req(type(h) is int and abs(h)<=24)
    req(all(type(t[k]) is bool for k in ('chiral','require_color','require_weak','require_charged')))
    catalog=tuple((r,z) for r in REPS if r in reps for z in sorted(charges))
    if t['mode']=='search':
        # Bound both independent enumeration algorithms before running either.
        k=n//2; l=n-k; m=len(catalog)
        req(comb(m+k-1,k)+(0 if k==l else comb(m+l-1,l))<=100000)
        profiles=0
        for rs in combinations_with_replacement([r for r in REPS if r in reps],n):
            ds=[REP[r] for r in rs]
            if sum(c*w for c,w in ds) or sum((3 if c else 1) for c,w in ds if w==2)%2:continue
            if t['require_color'] and not any(c for c,w in ds):continue
            if t['require_weak'] and not any(w==2 for c,w in ds):continue
            profiles+=1
        req(profiles*len(charges)**(n-1)<=2_000_000)
        return catalog,None
    rows=t['spectrum'];req(type(rows) is list and len(rows)==n)
    req(all(type(x) is list and len(x)==2 and type(x[0]) is str and type(x[1]) is int and tuple(x) in catalog for x in rows))
    ids=tuple(catalog.index(tuple(x)) for x in rows);req(ids==tuple(sorted(ids)))
    return catalog,ids
