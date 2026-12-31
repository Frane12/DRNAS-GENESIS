"""Finite exact independence certificate for the far-field quadrupole probes.
Every entry is an integer; pivots are tested over Q by exact elimination.
"""
from itertools import product
from math import gcd
from pathlib import Path
import json
from sympy import Matrix
def powers(p):
    return [(x,y,p-x-y) for x in range(p+1) for y in range(p+1-x)]
def row(v,p):
    x,y,z=v
    s=x*x+y*y+z*z
    # Quadrupole H=grad partial_33 (1/|y|) at the unit direction v/|v|.
    # h=|v|^3 H, D=|v|^4 grad H. Denominators do not affect rank.
    h=[(3*s-15*z*z)*v[i]+6*z*s*int(i==2) for i in range(3)]
    D=[[s*(3*s-15*z*z)*int(i==j)+(105*z*z-15*s)*v[i]*v[j]
         -30*z*s*(v[i]*int(j==2)+v[j]*int(i==2))+6*s*s*int(i==2 and j==2)
         for j in range(3)] for i in range(3)]
    assert sum(D[i][i] for i in range(3))==0
    out=[]
    for a in powers(p):
        cell=0
        for i,j in product(range(3),repeat=2):
            c=a[i]*(a[j]-int(i==j))
            if not c:continue
            val=c*D[i][j]
            for k in range(3):
                val*=h[k]**(a[k]-int(k==j)-int(k==i))
            cell+=val
        out.append(cell)
    return out
def profile(p):
    dims=len(powers(p))
    pts=[(x,y,z) for z in range(1,6) for x in range(-4,5) for y in range(-4,5) if gcd(gcd(x,y),z)==1]
    # Rational rank via fraction-free row elimination with primitive normalization
    piv={};selected=[]
    for v in pts:
        r=row(v,p)
        for k in sorted(piv):
            if r[k]:
                r=[piv[k][k]*a-r[k]*b for a,b in zip(r,piv[k])]
                g=gcd(*r)
                if g:r=[x//g for x in r]
        if any(r):
            piv[next(i for i,t in enumerate(r) if t)]=r
            selected.append(v)
        if len(piv)==dims:break
    print(p,dims,len(piv))
    if len(piv)<dims:
        print(Matrix([row(v,p) for v in selected]).nullspace()[:2])
        return
    det=Matrix([row(v,p) for v in selected]).det(method='domain-ge')
    assert det
    return dict(p=p,points=selected,dimension=dims,determinant=str(det))
if __name__=='__main__':
    data=[profile(p) for p in (4,6,8)]
    Path('quadrupole.json').write_text(json.dumps(data,indent=2))
