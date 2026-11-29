"""Find a sector with more Weyl partners on one side than the other."""
from collections import Counter
from mass_domain import parse
from nhc import digest
from time import monotonic
from audit_spectrum import residual

def challenge(t,seconds=1,budget=4096):
    end=monotonic()+seconds;n=0
    try:
        rows,h,w,ys=parse(t)
        if t['mode']!='generic' or not t['require_full_mass']:return None,'NOT_REQUESTED',0
        if any(residual(t['spectrum_task'],rows).values()):return None,'INVALID_TASK',0
        l=Counter();r=Counter()
        for rep,z in rows:
            a=1 if rep in ('c','q') else -1 if rep in ('cb','qb') else 0
            if rep in ('q','qb','l'):
                l[a,z+h]+=1;l[a,z-h]+=1
            else:r[-a,-z]+=1
        for a,b in sorted(l.keys()|r.keys()):
            if n>=budget or monotonic()>=end:return None,'BUDGET_EXHAUSTED',n
            n+=1;L,R=l[a,b],r[a,b]
            if L!=R:
                k=1 if L>R else -1
                return {'task_sha256':digest(t),'status':'FULL_MASS_OBSTRUCTED','witness':[a,b,k,max(L,R),min(L,R)]},'WITNESS_CANDIDATE',n
        return None,'NO_WITNESS',n
    except (ValueError,TypeError,KeyError,ArithmeticError):return None,'INVALID_TASK',n
