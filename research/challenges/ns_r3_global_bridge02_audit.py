#!/usr/bin/env python3
"""Exact arithmetic audit only; not a PDE solver or proof verifier."""
from fractions import Fraction as F
from itertools import product
import json
from hashlib import sha256
from pathlib import Path

CB, CH = 14, 2
K = 104*CB*CH
assert K == 2912
assert F(1,256)+F(1,676)<F(1,64)
assert 8*F(1,16)==F(1,2)
assert 4*F(22,7)/26<F(1,2)
assert F(5,4)-F(1,4)==1
assert F(2,3)-F(1,3)==F(1,3)
assert F(1,3)+F(1,2)==F(5,6)
scale=0
for le,ve in product(range(-8,9),repeat=2):
    L,nu=F(2)**le,F(2)**ve
    h=nu/(26*CB*L)**2
    window=nu/(256*CB**2*L**2)
    minimum=nu/(64*CB**2*L**2)
    r=nu/(4*K*L)
    assert h+window<minimum
    assert (K*L**2/nu)*r==L/4
    assert L*r==nu/(4*K)
    assert 8*CB*L**2*F(1,16)/(CB*L)==L/2
    scale+=1
truncation=0
# r_vort = Lambda*y^2. Divide f_Lambda by Lambda^(3/2).
for i in range(1,257):
    y=F(i,32)
    fv=y**4/2 if y<=1 else F(2,3)*y**3-F(1,6)
    if y>=1:
        assert fv-y**3/2==(y**3-1)/6>=0
    else:
        assert fv==y**4/2
    truncation+=1
geometry=0
for n in range(1,65):
    # r/ell=q^4, R/ell=q^2, so (r/ell)/(R/ell)^(3/2)=q.
    q=F(1,2)**n
    r,R=q**4,q**2
    assert R>=2*r
    assert R**2==r and r/q**3==q
    # A critical mass per terminal window is compatible with shrinking volume/time.
    assert sum(F(1,4)**j for j in range(1,n+1))==(1-F(1,4)**n)/3
    assert sum(F(1,2)**j for j in range(1,n+1))==1-F(1,2)**n
    geometry+=1
print(json.dumps(dict(status='PASS_EXACT_ARITHMETIC_ONLY',gradient_constant=K,scale_fixtures=scale,truncation_fixtures=truncation,geometry_ledger_fixtures=geometry,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),native_CORE='NOT_RUN',independent_continuum_review='PENDING',universal_regularity='UNKNOWN'),sort_keys=True))
