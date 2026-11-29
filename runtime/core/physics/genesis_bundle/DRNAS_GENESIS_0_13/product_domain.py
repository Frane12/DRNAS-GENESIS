"""Restricted SU(3)xSU(2)xU(1) polynomial sectors. q=6Y; conjugate
fundamental is dual (-1). Independent commuting component variables; no spinor/EFT claims.
"""
from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
from math import comb,prod
import re

def req(x):
    if not x: raise ValueError('invalid product-group task/certificate')
def rat(x):
    req(type(x) is int or (type(x) is str and len(x)<=80 and re.fullmatch(r'[+-]?\d+(?:/[1-9]\d*)?',x,re.ASCII)))
    q=Q(x);req(abs(q.numerator)<=10**30 and q.denominator<=10**30);return q

def parse(t):
    req(type(t) is dict and t.get('mode') in ('sector','check','higgs'))
    if t['mode']=='higgs':
        req(set(t)=={'mode','m2','lambda'});m,l=rat(t['m2']),rat(t['lambda']);req(l>0);return m,l
    req(set(t)==({'mode','fields'} if t['mode']=='sector' else {'mode','fields','candidate'}))
    fs=t['fields'];req(type(fs) is list and 1<=len(fs)<=4)
    seen=set();dims=[];degree=0
    for f in fs:
        req(type(f) is dict and set(f)=={'name','su3','su2','q','power'})
        name=f['name'];req(type(name) is str and re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,15}',name) and name not in seen);seen.add(name)
        a,b,q,p=(f[k] for k in ('su3','su2','q','power'));req(all(type(x) is int for x in (a,b,q,p)) and a in (-1,0,1) and b in (-1,0,1) and abs(q)<=24 and 1<=p<=4)
        d=(3 if a else 1)*(2 if b else 1);dims.append(d);degree+=p
    req(degree<=4 and prod(comb(d+f['power']-1,f['power']) for d,f in zip(dims,fs))<=384)
    return fs,dims

def monomials(fs,ds):
    # Each monomial is a tuple of sorted component-index tuples, one per field.
    return list(product(*(combinations_with_replacement(range(d),f['power']) for f,d in zip(fs,ds))))

def vec(x,n):
    req(type(x) is list and len(x)==n);return [rat(v) for v in x]

def generators():
    # 0=U1; diagonal Cartan and all off-diagonal elementary matrices of sl(3),sl(2)
    return [(0,0,0)]+[(n,i,j) for n in (3,2) for i in range(n) for j in range(n) if i!=j]+[(n,i,i) for n in (3,2) for i in range(n-1)]

def components(f):
    return list(product(range(3 if f['su3'] else 1),range(2 if f['su2'] else 1)))
