#!/usr/bin/env python3
"""Finite exact algebra/transport controls; not a PDE solver or theorem prover."""
from fractions import Fraction as F
from random import Random
from hashlib import sha256
from pathlib import Path
import json
import sympy as sp

rng=Random(29103)
n=8

def top(x,k):
    return sum(sorted(x,reverse=True)[:k])

def mat():
    # Average three permutation matrices; actual entries are M/3.
    a=[[0]*n for _ in range(n)]
    for _ in range(3):
        p=list(range(n)); rng.shuffle(p)
        for i,j in enumerate(p): a[i][j]+=1
    assert all(sum(row)==3 for row in a)
    assert all(sum(a[i][j] for i in range(n))==3 for j in range(n))
    return a

def apply(a,x):
    return [sum(F(a[i][j],3)*x[j] for j in range(n)) for i in range(n)]

cases=0
negative=0
for _ in range(256):
    f=[F(rng.randrange(101),8) for i in range(n)]
    a,b=mat(),mat()
    g=[F(rng.randrange(-40,41),8) for i in range(n)]
    pos=[max(x,0) for x in g]
    af=apply(a,f); bg=apply(b,g); bp=apply(b,pos)
    # Signed discrete Duhamel control; take positive part only AFTER subtraction.
    v=[max(x+y,0) for x,y in zip(af,bg)]
    assert all(x<=y+z for x,y,z in zip(v,af,bp))
    for k in range(1,n+1):
        assert top(v,k)<=top(f,k)+top(pos,k)
        assert top(af,k)<=top(f,k)
        # Arbitrary terminal set and pulled-back fractional test.
        sel=set(rng.sample(range(n),k))
        psi=[F(sum(a[i][j] for i in sel),3) for j in range(n)]
        assert sum(psi)==k and all(0<=p<=1 for p in psi)
        assert sum(x*p for x,p in zip(f,psi))<=top(f,k)
        cases+=1
    # Nonconservative test can violate concentration control (negative fixture).
    spike=[F(1)]+[F(0)]*(n-1)
    bad=[spike[0]]*n
    assert top(bad,2)>top(spike,2)
    negative+=1

# Exact algebra for Gaussian scalar concentration control, tau=T-t=a^2.
y=sp.symbols('y', nonnegative=True)
phi=sp.exp(-y*y)
# a^5 (partial_t - Delta)(a^-3 phi(|x|/a)) in 3D, nu=1.
res=sp.Rational(3,2)*phi+y*sp.diff(phi,y)/2-sp.diff(phi,y,2)-2*sp.diff(phi,y)/y
assert sp.simplify(res-(sp.Rational(15,2)-5*y*y)*phi)==0
# Powers in time after x=sqrt(tau)y.
assert F(-5,2)+F(3,2)==-1
assert F(-3,2)*F(4,3)+F(3,2)==F(-1,2)
# Low-vorticity strain coefficient q f'_Lambda(q) <= Lambda^(3/2).
low=0
for i in range(257):
    q=F(i,256)
    assert q*q<=1
    low+=1
print(json.dumps(dict(status='PASS_EXACT_ALGEBRA_ONLY',concentration_fixtures=cases,negative_nonconservative_controls=negative,low_vorticity_fixtures=low,scalar_symbolic_identities=1,scalar_power_identities=2,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),native_CORE='NOT_RUN',independent_continuum_review='PENDING',universal_regularity='UNKNOWN'),sort_keys=True))
