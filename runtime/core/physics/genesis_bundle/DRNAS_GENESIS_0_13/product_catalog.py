"""Illustrative one-generation SM quantum numbers (left Weyl notation).
All are provided inputs. No inference of the representations or hypercharges.
"""
from itertools import combinations_with_replacement

def field(name,su3,su2,q,power=1):return dict(name=name,su3=su3,su2=su2,q=q,power=power)
H=field('H',0,1,3);Hb=field('Hb',0,-1,-3)
Q=field('Q',1,1,1);Uc=field('Uc',-1,0,-4);Dc=field('Dc',-1,0,2);L=field('L',0,1,-3);Ec=field('Ec',0,0,6)
S=field('S',1,0,-2);Sb=field('Sb',-1,0,2)
MATTER=(Q,Uc,Dc,L,Ec)

def sector(*fs):
    fields=[]
    for f in fs:
        old=next((x for x in fields if x['name']==f['name']),None)
        if old:old['power']+=f['power']
        else:fields.append(dict(f))
    return {'mode':'sector','fields':fields}

def cubic_panel():
    for a,b in combinations_with_replacement(MATTER,2):
        for h in (H,Hb):yield a['name']+' '+b['name']+' '+h['name'],sector(a,b,h)
