"""Finite one-loop fixed-content gauge RG domain. All input numbers exact rationals."""
import re
from fractions import Fraction as F
from spectrum_domain import parse as spectrum_parse

def req(v):
    if not v:raise ValueError('invalid RG task')

def number(v):
    req(type(v) is int or (type(v) is str and len(v)<=40 and re.fullmatch(r'-?[0-9]+(?:/[1-9][0-9]*)?',v)))
    q=F(v);req(abs(q.numerator)<=10**12 and q.denominator<=10**9)
    return q

def parse(t):
    req(type(t) is dict and set(t)=={'spectrum_task','copies','inverse_alpha0','tau_end','inverse_floor','require'})
    s=t['spectrum_task'];cat,ids=spectrum_parse(s)
    req(ids is not None and s['higgs_charge']>0)
    req(type(t['copies']) is int and 1<=t['copies']<=12)
    req(type(t['inverse_alpha0']) is list and len(t['inverse_alpha0'])==3)
    a=tuple(map(number,t['inverse_alpha0']));end=number(t['tau_end']);floor=number(t['inverse_floor'])
    req(0<floor<=10000 and all(floor<=x<=10000 for x in a) and 0<=end<=10000)
    req(type(t['require']) is str and t['require'] in ('analysis','af','window','both'))
    return [cat[i] for i in ids],s['higgs_charge'],t['copies'],a,end,floor
