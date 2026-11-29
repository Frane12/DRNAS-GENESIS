"""Independent AR07 exact checker (Python stdlib; polynomial arithmetic from AR06).
Certifies completeness of polynomial first integrals modulo constants up to D;
other discovered laws are sound but not claimed complete.
"""
from fractions import Fraction as Q
from itertools import product
import re
from .ar06_kernel import need, rat, digest, decode, encode, add, scale, mul, deriv, lie
SCHEMA='drnas.ar07.1'

def parse(t):
    need(type(t)==dict and set(t)=={'kind','variables','field','max_degree'},'bad task fields')
    names=t['variables']; n=len(names) if type(names)==list else 0
    need(t['kind']=='invariants' and 2<=n<=4 and all(type(x)==str and re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,31}',x) for x in names) and len(set(names))==n,'bad variables')
    d=t['max_degree']; need(type(d)==int and 1<=d<=6 and len(mons(n,d))<=130,'unsupported search degree or monomial budget')
    need(type(t['field'])==list and len(t['field'])==n and all(type(r)==list and len(r)<=128 for r in t['field']),'bad field')
    return n,d,[decode(r,n,5) for r in t['field']]

def mons(n,d):return sorted((e for e in product(range(d+1),repeat=n) if sum(e)<=d),key=lambda e:(sum(e),e))

def rank(vectors):
    """Sparse rational elimination with smallest index pivot, independent of SymPy."""
    piv={}
    for row in vectors:
        r={k:Q(v) for k,v in row.items() if v}
        while r:
            k=min(r); a=r[k]
            if k not in piv:
                piv[k]=scale(r,1/a);break
            r=add(r,scale(piv[k],-a))
    return len(piv)

def operator_rank(n,d,F):return rank(lie({e:Q(1)},F) for e in mons(n,d)[1:])

def value(p,x):
    out=Q(0)
    for e,c in p.items():
        for a,k in zip(x,e):c*=a**k
        out+=c
    return out

def ratio_nonconstant(p,q):return rank([p,q])==2

def gradient(p,q,x):
    n=len(x)
    if q is None:return {i:value(deriv(p,i),x) for i in range(n)}
    v=value(q,x);need(v!=0,'witness denominator zero')
    u=value(p,x)
    return {i:(value(deriv(p,i),x)*v-u*value(deriv(q,i),x))/(v*v) for i in range(n)}

def verify(t,c):
    n,d,F=parse(t); z=(0,)*n
    need(type(c)==dict and set(c)=={'schema','task_sha256','polynomial_basis','rational_laws','exponential_laws','independence_point','independence_indices'},'bad certificate fields')
    need(c['schema']==SCHEMA and c['task_sha256']==digest(t),'task or schema mismatch')
    raw=c['polynomial_basis']; count=len(mons(n,d))-1
    need(type(raw)==list and len(raw)<=count,'bad basis size')
    basis=[decode(p,n,d) for p in raw]
    need(all(p and z not in p and not lie(p,F) for p in basis),'not a nonconstant normalized first integral')
    need(rank(basis)==len(basis),'dependent polynomial basis')
    r=operator_rank(n,d,F);need(len(basis)+r==count,'incomplete basis')
    laws=c['rational_laws'];need(type(laws)==list and len(laws)<=64,'bad rational law list'); pairs=[]
    for row in laws:
        need(type(row)==dict and set(row)=={'numerator','denominator','cofactor'},'bad rational law')
        p=decode(row['numerator'],n,d);q=decode(row['denominator'],n,d);h=decode(row['cofactor'],n,4)
        need(p and q and h and ratio_nonconstant(p,q),'constant ratio or invalid denominator/cofactor')
        need(lie(p,F)==mul(h,p) and lie(q,F)==mul(h,q),'Darboux identities fail')
        pairs.append((p,q))
    exp=c['exponential_laws'];need(type(exp)==list and len(exp)<=64,'bad exponential law list')
    for row in exp:
        need(type(row)==dict and set(row)=={'polynomial','rate'},'bad exponential law')
        p=decode(row['polynomial'],n,d);a=rat(row['rate']);need(p and a!=0 and lie(p,F)==scale(p,a),'exponential identity fails')
    # A nonzero Jacobian minor at one rational point proves local functional independence.
    all_laws=[(p,None) for p in basis]+pairs
    point=c['independence_point']; ix=c['independence_indices'];need(type(ix)==list and len(ix)<=n and all(type(i)==int and 0<=i<len(all_laws) for i in ix) and len(set(ix))==len(ix),'bad witness indices')
    if ix:
        need(type(point)==list and len(point)==n,'bad witness point');x=list(map(rat,point))
        need(rank(gradient(*all_laws[i],x) for i in ix)==len(ix),'dependence witness fails')
    else:need(point is None,'empty witness must have null point')
    return {'claim':'BOUNDED_POLYNOMIAL_BASIS_AND_VERIFIED_LAWS','polynomial_degree_bound':d,'nonconstant_polynomial_dimension':len(basis),'operator_rank':r,'monomial_count_mod_constants':count,'polynomial_basis':[encode(p) for p in basis],'rational_law_count':len(laws),'exponential_law_count':len(exp),'functional_independence_lower_bound':len(ix),'scope':'exact polynomial first integrals modulo constants through degree bound; rational laws on intervals with nonzero denominator; exponential laws along solutions; independence is a lower bound; no completeness claim for rational or exponential laws'}

def audit(t,r):
    need(type(r)==dict and set(r)=={'status','certificate','verified','trace'} and r['status']=='VERIFIED','bad report')
    v=verify(t,r['certificate']);need(v==r['verified'],'report mismatch');return v
