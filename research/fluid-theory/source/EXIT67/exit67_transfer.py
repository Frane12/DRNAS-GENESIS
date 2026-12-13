"""Exact rational EXIT67 transfer checks. Does NOT establish the input error assumptions."""
from fractions import Fraction as F
from pathlib import Path
import json
base=Path(__file__).parent
g=json.loads((base/'exit67_gamma_12.json').read_text())
y=json.loads((base/'exit67_endpoint_12.json').read_text())
a=F(31729,400000);T=F(12,5);dt=F(1,10)
rows=g['rows'];v=[F(x['M_upper']) for x in rows];G=[F(x['Gamma_upper']) for x in rows]
trap=lambda w:dt*(sum(w[1:-1])+(w[0]+w[-1])/2)
IG=trap(G);IM=trap(v)
assert IG==F(g['Gamma_upper'])
e=F(9,1000); E=F(58,10000)
upper_G=IG+F(109,200)/a*(IM*e+T*e*e)
upper_Y=F(y['rows'][-1]['endpoint_upper'])+E
assert upper_G<F(4,5) and upper_Y<F(1031,5000)
print('conditional Gamma:',upper_G,float(upper_G))
print('conditional chi^-1 endpoint:',upper_Y,float(upper_Y))
