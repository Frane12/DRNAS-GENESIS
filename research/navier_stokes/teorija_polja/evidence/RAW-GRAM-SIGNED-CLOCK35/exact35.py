"""Exact scalar tests of the five-leg clock; not a PDE certificate."""
from fractions import Fraction as F
from random import Random
import json
from pathlib import Path

def run():
    rng=Random(41635)
    for _ in range(2000):
        p=[rng.randint(-30,30) for _ in range(3)]
        q=[rng.randint(-30,30) for _ in range(3)]
        r=[-x-y for x,y in zip(p,q)]
        P,Q,R=sorted(sum(x*x for x in k) for k in (p,q,r))
        b2=F(rng.randint(1,10000),rng.randint(1,10));B2=min(R,b2)*F(rng.randint(0,100),100)
        assert 2*(P+Q)>=R
        assert P+Q+R+2*b2>=F(7,2)*B2
    for _ in range(2000):
        r=F(rng.randint(1,1000),rng.randint(1,100));b=F(rng.randint(1,1000),rng.randint(1,100))
        assert F(3,2)*(r*r+2*b*b)-(r+b)**2==F(1,2)*(r-2*b)**2>=0
    return {'rate_checks':2000,'resolvent_checks':2000,'scope':'exact scalar identities, not NS trajectory certification'}
if __name__=='__main__':
    x=run();Path(__file__).with_name('exact.json').write_text(json.dumps(x,indent=2)+'\n');print(x)
