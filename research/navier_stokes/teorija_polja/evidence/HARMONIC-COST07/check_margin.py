"""Exact scalar regression for the clipped absorption bound; not a PDE solver."""
from fractions import Fraction as Q
import random, json
rng=random.Random(15122026)
def positive(): return Q(rng.randrange(1,201),rng.randrange(1,201))
counts={'checks':0,'positive_margin':0,'nonpositive_margin':0,'strict_positive_b':0,'degenerate_z':0,'violations':0}
for i in range(12000):
    nu=positive(); z=Q(0) if i%19==0 else positive(); w=z+positive(); e=w*w-z*z
    m=positive(); c=nu*Q(rng.randrange(0,201),100)
    pl=m*z-Q(rng.randrange(0,101),100)*m*z
    ph=c*z*w-Q(rng.randrange(0,101),100)*c*z*w
    b=pl+ph-nu*w*w
    d=max(Q(0),1-c/nu)
    assert z*w<=z*z+e/2
    assert b<=m*z-(nu-c)*z*z-(nu-c/2)*e
    assert 4*nu*d*(b+(nu-c/2)*e)<=m*m
    if d>0:
        counts['positive_margin']+=1
        if b>0:
            counts['strict_positive_b']+=1
            assert 1/b>=4*nu*d/(m*m)
            # refined inverse margin if the shifted denominator is positive
            den=m*m-4*nu*d*(nu-c/2)*e
            assert den>0 and 1/b>=4*nu*d/den
    else:counts['nonpositive_margin']+=1
    counts['degenerate_z']+=z==0
    counts['checks']+=1
print(json.dumps(counts,indent=2))
