"""Use the existing source-bound DRNAS CORE/NS-SAT finite orchestra on XOR parity.
The analytic continuum proof lives separately in phase/verify.py and README.md."""
from itertools import product
from math import prod
from pathlib import Path
import argparse, sys
p=argparse.ArgumentParser()
p.add_argument('--engine',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
a=p.parse_args()
sys.path.insert(0,str(a.engine.resolve()))
from finite import query
a.out.mkdir(parents=True,exist_ok=True)
rows=list(product((-1,1),repeat=4))
b=(2,-4,4,22)
valid=[prod(s)==1 for s in rows]
score=[sum(c*v for c,v in zip(b,s)) for s in rows]
assert max(z for v,z in zip(valid,score) if v)==28
assert max(score)==32
bad=query(a.out,'xor_over_28',valid,[z>28 for z in score],'Even triad parity and P>28 (finite algebraic necessary relation)')
good=query(a.out,'xor_at_28',valid,[z==28 for z in score],'Even triad parity and attainable P=28')
assert bad['core']['status']=='UNSAT' and good['core']['status']=='SAT'
print('Finite DRNAS CORE parity negative and positive controls PASS')
