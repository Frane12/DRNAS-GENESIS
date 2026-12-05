#!/usr/bin/env python3
"""Finite arithmetic pre-admission replay, not an NS trajectory."""
from fractions import Fraction as F
from math import comb
from itertools import product
import json

def mul(a,b):
    out={}
    for i,x in a.items():
        for j,y in b.items():
            out[i+j]=out.get(i+j,F(0))+x*y
    return out

def moment(a):
    return sum((c/F(k+1) for k,c in a.items()),F(0))

def main():
    counts=dict(angular=0,radial=0,ballast=0,scaling=0,negative=0)
    def angular(p):
        return sum((F(c)*F(comb(2*k,k),(k+1)*2*4**k) for k,c in p.items()),F(0))
    for p,want in [({0:-1,1:4,2:-3},F(-3,16)),({0:1,1:-6,2:9},F(5,16)),({1:1,2:-1},F(1,16))]:
        assert angular(p)==want;counts['angular']+=1
    for k in range(1,13):
        f={2*j:F((-1)**j*comb(k,j)) for j in range(k+1)}
        f2=mul(f,f); f4=mul(f2,f2)
        J={j+5:c/F(j+5) for j,c in f2.items()}
        r5f4={j+5:c for j,c in f4.items()}
        radial=moment(r5f4)
        beta=F(1,(4*k+1)*(4*k+2)*(4*k+3))
        second=moment(mul({j:(j+1)*c for j,c in f2.items()},J))
        assert radial==beta>0 and second==-radial
        assert (3*radial+second)/8==beta/4
        counts['radial']+=1
    for s,e,w,b,g in product(range(2,18),range(1,5),range(1,5),range(1,4),range(1,4)):
        if s*e<=w:continue
        R=s*s; a2=F(s*e-w,b*R**3)
        assert F(w+a2*b*R**3,s)==e
        assert a2*R*g==F((s*e-w)*g,b*R**2)
        assert a2*R*g<=F(e*g,b*s**3)
        counts['ballast']+=1
    for s,A in product(range(2,65),range(1,9)):
        ell=F(1,s); amp=s*A
        # all spatial factors, then the NS parabolic time factor
        assert amp**4*ell**2/s**2==A**4
        assert amp**3*ell/s**2==A**3
        assert amp**2*ell/s**2==F(A**2,s)
        assert amp**2*ell**3==F(A**2,s)
        counts['scaling']+=1
    for s in range(2,65):
        assert F(1,s)!=1  # missing ballast cannot preserve fixed energy
        assert F(1,s**2)<F(1,s)  # critical time vanishes faster than energy
        counts['negative']+=1
    print(json.dumps(dict(counts=counts,scope='finite arithmetic only; no native experiment or PDE solver',analytic_review='PENDING',universal_regularity='UNKNOWN'),sort_keys=True))
if __name__=='__main__':main()
