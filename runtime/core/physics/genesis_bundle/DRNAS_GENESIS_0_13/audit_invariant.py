"""Exact verifier; no SymPy, search, floating point, or generator result trusted."""
from fractions import Fraction as Q
from math import prod
from invariant_domain import parse,candidate,rat,require

def lie(field,p,n):
    out={}
    for e,c in p.items():
        for i,k in enumerate(e):
            if k:
                for f,v in field[i].items():
                    z=tuple(e[j]+f[j]-(j==i) for j in range(n))
                    out[z]=out.get(z,Q(0))+c*k*v
    return {e:c for e,c in out.items() if c}
def comm(g,a,n):
    return [[sum((a[i][k]*g[k][j]-g[i][k]*a[k][j] for k in range(n)),Q(0)) for j in range(n)] for i in range(n)]
def verify(t,c):
    model,requested=parse(t);a=candidate(c['candidate'],t);n=t['n'];kind=t['kind'];status=c['status']
    if requested is not None and requested!=a:return False
    if kind=='ode':
        r=lie(model,a,n)
        if status=='INVARIANT_CERTIFIED':return not r
        if status!='INVARIANT_REFUTED' or requested is None:return False
        v=rat(c['witness']['value'])
        if 'point' in c['witness']:
            pt=list(map(rat,c['witness']['point']))
            return len(pt)==n and v!=0 and sum(k*prod(x**j for x,j in zip(pt,e)) for e,k in r.items())==v
        e=c['witness']['index']
        return len(e)==n and all(type(i) is int and i>=0 for i in e) and sum(e)<=6 and v!=0 and r.get(tuple(e),0)==v
    r=comm(model,a,n)
    if status=='INVARIANT_CERTIFIED':return all(not v for row in r for v in row)
    if status!='INVARIANT_REFUTED' or requested is None:return False
    i,j=c['witness']['index'];v=rat(c['witness']['value'])
    return type(i) is int and type(j) is int and 0<=i<n and 0<=j<n and v!=0 and r[i][j]==v
