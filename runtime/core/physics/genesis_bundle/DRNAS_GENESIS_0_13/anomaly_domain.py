"""Bounded one-generation left-Weyl hypercharge problem; no inferred field content."""
from fractions import Fraction as Q
import re
COUPLINGS=('up','down','lepton','dirac','majorana')
CONDITIONS=('su3_mixed','su2_mixed','gravity_mixed','abelian_cubic',*COUPLINGS)

def req(x):
    if not x: raise ValueError('invalid anomaly task or certificate')

def rat(x):
    req(type(x) is int or (type(x) is str and len(x)<=80 and re.fullmatch(r'[+-]?\d+(?:/[1-9]\d*)?',x,re.ASCII)))
    z=Q(x);req(abs(z.numerator)<=10**30 and z.denominator<=10**30);return z

def parse(t):
    req(type(t) is dict and t.get('mode') in ('derive','check'))
    req(set(t)==({'mode','neutrino','couplings'} | ({'charges'} if t['mode']=='check' else set())))
    req(type(t['neutrino']) is bool and type(t['couplings']) is list)
    cs=t['couplings'];req(len(cs)<=5 and all(type(x) is str and x in COUPLINGS for x in cs) and len(set(cs))==len(cs))
    req(t['neutrino'] or not any(x in cs for x in ('dirac','majorana')))
    names=['Q','Uc','Dc','L','Ec']+(['Nc'] if t['neutrino'] else [])+['H']
    if t['mode']=='check':
        req(type(t['charges']) is list and len(t['charges'])==len(names))
        return names,tuple(x for x in COUPLINGS if x in cs),[rat(x) for x in t['charges']]
    return names,tuple(x for x in COUPLINGS if x in cs),None
