"""NEMESIS checks proposed field assignments independently using explicit sums."""
from spectrum_domain import parse,CONDITIONS
from nhc import digest
from time import monotonic

def challenge(t,seconds=1,budget=4096):
    stop=monotonic()+seconds
    try:
        cat,ids=parse(t)
        if ids is None:return None,'NOT_SUPPORTED',0
        rows=[cat[i] for i in ids];by={k:[z for r,z in rows if r==k] for k in ('s','l','c','q','cb','qb')}
        s,l,c,q,b,p=(by[k] for k in ('s','l','c','q','cb','qb'))
        mass=0
        if t['chiral']:
            mass=int(0 in s or any(-z in b for z in c) or any(-z in p for z in q) or any(-z in s[i+1:] for i,z in enumerate(s)) or any(-z in l[i+1:] for i,z in enumerate(l)))
        vals=(len(c)+2*len(q)-len(b)-2*len(p),sum(c+b)+2*sum(q+p),sum(l)+3*sum(q+p),sum(s)+2*sum(l)+3*sum(c+b)+6*sum(q+p),sum(z**3 for z in s)+2*sum(z**3 for z in l)+3*sum(z**3 for z in c+b)+6*sum(z**3 for z in q+p),(len(l)+3*(len(q)+len(p)))%2,mass,int(t['require_color'] and not(c or b or q or p)),int(t['require_weak'] and not(l or q or p)),int(t['require_charged'] and not any(z for r,z in rows)))
        for i,(k,x) in enumerate(zip(CONDITIONS,vals)):
            if monotonic()>=stop or i>=budget:return None,'BUDGET_EXHAUSTED',i
            if x:return {'task_sha256':digest(t),'status':'SPECTRUM_REFUTED','witness':[k,x]},'WITNESS_CANDIDATE',i+1
        return None,'NO_WITNESS',len(vals)
    except (ValueError,TypeError,KeyError,ArithmeticError):return None,'INVALID_TASK',0
