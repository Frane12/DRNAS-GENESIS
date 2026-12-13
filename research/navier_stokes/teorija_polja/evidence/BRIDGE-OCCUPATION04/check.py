"""Exact rational regression of spectral and weighted energy-clock inequalities.
Synthetic radial measures only; not NS trajectories or an interval PDE proof.
"""
from fractions import Fraction as F
from random import Random
from math import isqrt
import json
from pathlib import Path
A0=F(18990617,5898240); beta=F(27,100)
# 3 sqrt(3)/16 < 13/40; and the RENEWAL03 low-strain coefficient < beta.
assert F(27,256)<F(13,40)**2
assert (beta*A0*F(314159,100000))**2*5*8**5>1105**2  # pi > 3.14159
assert F(3,10)*F(13,40)*(10+beta*F(11,20))<1
assert F(11,20)**2>F(3,10)
def sqrt_up(x):
    n,d=x.numerator*10**18,x.denominator
    a=isqrt(n//d); a+=int(a*a*d<n)
    assert a*a*d>=n
    return F(a,10**9)
rng=Random(4404); count=0; bad=0; good=0; positive_envelope=0
for _ in range(1000):
    k=F(rng.randrange(1,100),rng.randrange(1,20));nu=F(rng.randrange(1,10),10)
    p=[F(rng.randrange(1,100),rng.randrange(1,20)) for j in range(12)]
    e=[F(rng.randrange(1,100),100) for j in p]
    w=[r*r/(r*r+k*k) for r in p]
    H=sum(r*a*b for r,a,b in zip(p,e,w))
    # Scale measure so H <= nu^2. The smaller Sobolev threshold is NOT tested here.
    scale=min(F(1),nu*nu/H)*F(rng.randrange(1,11),10)
    e=[a*scale for a in e]
    E=sum(e); H=sum(r*a*b for r,a,b in zip(p,e,w)); Q=k*E
    Z=sum(r*r*a for r,a in zip(p,e)); BH=sum(r**3*a*b for r,a,b in zip(p,e,w));
    ell=sum(r*a*b*(1-b) for r,a,b in zip(p,e,w))/H
    assert H<=nu*nu and ell>0
    assert ell*H<=F(13,40)*Q
    assert k*H<=Z/2
    assert BH>=k*k*H*(1/ell-1)
    count+=3
    # Exactly decide the conservative test 1/ell < 10 + beta sqrt(Q)/nu.
    x=1/ell-10
    outside=x<0 or x*x<beta*beta*Q/(nu*nu)
    if outside:
        bad+=1
        assert Q>F(3,10)*H
        assert 4*nu*E*Z>F(12,5)*nu*H*H
    else:good+=1
    if Q<=F(3,10)*H:assert not outside
    # Rational outward root bounds for the upper renewal envelope, no actual RHS.
    Es=E*F(rng.randrange(10,51),10)
    W=k*(9+beta*sqrt_up(k*Es)/nu)
    Rbar=A0*nu*(H*k*k*(9+beta*sqrt_up(Q)/nu)-BH)
    assert W>0 and (Rbar+A0*nu*BH)/W<=A0*nu*Z/2
    assert max(F(0),Rbar)/W<=A0*nu*Z/2
    positive_envelope+=int(Rbar>0)
    count+=2
# Explicit one-shell fixtures in both regimes; ensure low-Q test is nonvacuous.
# For a shell at radius r, H=r E w, Q/H=k/(r*w).
for x in [F(1,2),F(1),F(2),F(4),F(10),F(100)]:
    k=F(1);r=x;nu=F(1);w=r*r/(r*r+k*k);H=F(1,10);E=H/(r*w);Z=r*r*E;ell=1-w;Q=k*E
    d=1/ell-10;outside=d<0 or d*d<beta*beta*Q/(nu*nu)
    if Q<=F(3,10)*H:assert not outside
    if outside:assert 4*nu*E*Z>F(12,5)*nu*H*H
out=dict(scope='exact rational radial fixtures; not PDE',seed=4404,mixtures=1000,base_inequalities=count,outside=bad,inside=good,positive_upper_envelope=positive_envelope,one_shell_fixtures=6)
Path(__file__).with_name('result.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
