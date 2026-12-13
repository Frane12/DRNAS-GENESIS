"""Exact rational EXIT68 replay; no assertion of exact-reference error bounds."""
from fractions import Fraction as F
from pathlib import Path
import json
base=Path(__file__).parent
def beta(x):
    x=abs(x)
    return (4-6*x*x+3*x**3)/6 if x<=1 else (2-x)**3/6 if x<=2 else F(0)
for i in range(-160,161):
    x=F(i,40)
    assert beta(x)==sum(F(w,8)*beta(2*x-j) for j,w in zip(range(-2,3),(1,4,6,4,1)))
d=json.loads((base/'exit68_direction_2_12_all.json').read_text());m=json.loads((base/'exit68_mass.json').read_text())
I=F(d['integral_upper']); T=F(12,5);target=F(3,5000)
trap=lambda v:F(1,10)*(sum(v[1:-1])+(v[0]+v[-1])/2)
assert trap([F(r['upper']) for r in d['rows']])+F(d['time_quadratic_correction'])==I
ma=trap([F(r['M1_upper']) for r in m['rows']]);mb=trap([F(r['D2_upper']) for r in m['rows']]);assert ma==F(m['M1_integral']) and mb==F(m['D2_integral'])
rows=[]
for e1,e2 in [(F(1,1000),F(1,10000)),(F(1,1000),F(5,100000)),(F(5,1000),F(5,100000)),(F(2,1000),F(2,10000))]:
    extra=mb*e1+(ma+mb)*e2+T*(e1*e2+e2*e2/2);upper=I+extra
    rows.append(dict(e1=str(e1),e2=str(e2),extra=str(extra),upper=str(upper),upper_decimal=float(upper),conditional_pass=upper<target))
out=dict(status='conditional transfer only; e1/e2 uniform exact-reference reconstruction errors OPEN',integral_upper=str(I),integral_upper_decimal=float(I),margin=str(target-I),margin_decimal=float(target-I),refinement_checks=321,rows=rows)
(base/'exit68_replay.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
