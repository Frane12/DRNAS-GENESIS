"""Independent exact scalar-only replay of first-hit bookkeeping; no NS claim."""
from fractions import Fraction as F
from random import Random
import json
rng=Random(41614)
for j in range(5000):
    h=F(rng.randint(1,100),rng.randint(1,100)); eps=F(rng.randint(1,250),1000)
    Hs=h*eps*F(rng.randint(0,100),100); T=F(rng.randint(1,100),100)
    G=eps*F(rng.randint(0,100),100); g=G/T
    int_H=T*(Hs+h)/2
    int_PA=g*int_H*F(rng.randint(-100,100),100)
    int_visc=F(rng.randint(0,1000),100); theta=F(rng.randint(1,19),10)
    int_PT=theta*int_visc-F(rng.randint(0,100),100)
    int_PB=h-Hs+2*int_visc-int_PA-int_PT
    assert int_PB-(2-theta)*int_visc>=h*(1-2*eps)
# Omitted top hypothesis: H rises 1/4 to 1 from PT alone; no PB needed.
assert F(3,4)==F(0)+F(0)+F(3,4)-0
assert F(0)<F(1,2)
# Omitted low budget: H=(1+3t)/4, g=3/(1+3t), PA=gH=3/4.
for j in range(101):
    t=F(j,100); H=(1+3*t)/4; g=3/(1+3*t)
    assert g*H==F(3,4)
# Integral g=log(4)>1/4. These controls are scalar, not PDE trajectories.
print(json.dumps(dict(exact_scalar_fixtures=5000,omitted_premise_controls=2,scope="SCALAR_ONLY",global_R3="OPEN"),indent=2))
