"""Weak-coupling box for two-loop gauge beta coefficients, restricted diagonal Yukawa ansatz."""
from fractions import Fraction as F
from rg_domain import number,req
from spectrum_domain import parse as sp,REP

def parse(t):
    req(type(t) is dict and set(t)=={'spectrum_task','copies','epsilon','pairs','require'})
    s=t['spectrum_task'];cat,ids=sp(s);req(ids is not None and s['higgs_charge']>0)
    rows=[cat[i] for i in ids];h=s['higgs_charge'];n=t['copies'];eps=number(t['epsilon'])
    req(type(n) is int and 1<=n<=12 and 0<eps<=F(1,10))
    req(t['require'] in ('analysis','negative_su2','nonzero_y_fixed_point'))
    pairs=t['pairs'];req(type(pairs) is list and len(pairs)<=6)
    used=set();orient=set();out=[]
    for p in pairs:
        req(type(p) is list and len(p)==2 and all(type(i) is int and 0<=i<len(rows) for i in p))
        i,j=p; r,z=rows[i];s,w=rows[j];c,d=REP[r];cc,dd=REP[s]
        req(d==2 and dd==1 and c==-cc and abs(z+w)==h and j not in used and (i,z+w) not in orient)
        used.add(j);orient.add((i,z+w));out.append((i,j))
    req(pairs==sorted(pairs))
    return rows,h,n,eps,out
