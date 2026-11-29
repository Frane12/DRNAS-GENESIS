"""Restricted tree-level Weyl Yukawa mass problem. One colorless Higgs doublet."""
from spectrum_domain import parse as spectrum_parse,REP
from fractions import Fraction

def req(x):
    if not x:raise ValueError('invalid mass task')

def parse(t):
    req(type(t) is dict and t.get('mode') in ('generic','sample'))
    keys={'mode','spectrum_task','m2','lambda','require_full_mass'}
    req(set(t)==keys|({'couplings'} if t['mode']=='sample' else set()))
    s=t['spectrum_task'];cat,ids=spectrum_parse(s)
    req(ids is not None and s['chiral'] is True and s['higgs_charge']!=0)
    req(type(t['m2']) is int and -10000<=t['m2']<0 and type(t['lambda']) is int and 1<=t['lambda']<=10000)
    req(type(t['require_full_mass']) is bool and (t['mode']=='generic' or not t['require_full_mass']))
    rows=[cat[i] for i in ids];h=s['higgs_charge'];couplings={}
    if t['mode']=='sample':
        cs=t['couplings'];req(type(cs) is list and len(cs)<=30)
        for v in cs:
            req(type(v) is list and len(v)==4 and all(type(x) is int for x in v))
            i,j,k,y=v;req(0<=i<j<len(rows) and k in (-1,1) and abs(y)<=9 and (i,j,k) not in couplings)
            couplings[i,j,k]=y
    return rows,h,Fraction(-t['m2'],2*t['lambda']),couplings
