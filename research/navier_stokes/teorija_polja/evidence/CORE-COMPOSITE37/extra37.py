"""Additional fine and same-data parent control runs."""
import composite37 as m, composite36 as p, json
from fractions import Fraction as Q
from pathlib import Path
rows=[]
for A,B,D,h,mode in [('.64','.64','4','.0025','hybrid'),('.64','.64','4','.0025','fullpicard'),('.635','.635','2','.005','hybrid'),('.635','.635','4','.005','fullpicard'),('.63','.63','1','.005','fullpicard'),('.625','.625','1','.005','fullpicard')]:
    x=m.run(Q(A),Q(B),Q(D),mode,h=Q(h));x['step_proposed']=Q(h);rows.append(x);print(A,B,D,h,mode,x['status'],float(x['T']),float(x['best']),x['steps'],flush=True)
    Path('fine37.json').write_text(json.dumps(m.old.enc(dict(gate=m.c.GATE,nu=m.NU,rows=rows)),indent=2))
rows=[]
for A,B,D in [('.63','.63','2'),('.625','.625','1'),('.635','.635','4')]:
    x=p.run(Q(A),Q(B),Q(D),'tangent');rows.append(x);print(A,B,D,x['status'],float(x['T']),float(x['best']),x['steps'],flush=True)
Path('baseline37.json').write_text(json.dumps(p.old.enc(dict(gate=p.c.GATE,nu=p.NU,rows=rows)),indent=2))
