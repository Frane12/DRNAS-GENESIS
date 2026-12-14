"""Reconstruct the original H12 rational initial field from the frozen UNIFIED48 source."""
import json, sys, hashlib
from pathlib import Path
src=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(src/'research/navier_stokes/teorija_polja/evidence/RAW-H12-WINDOW39'))
import panel
from fractions import Fraction as F
case,field,Q=panel.case,panel.field,panel.Q
assert case['id']=='H12' and case['seed']==417150 and case['pairs']==5 and case['K']==6
assert F(case['nu'])==F(1,200) and F(case['amplitude'])==F(2,25) and panel.h==F(25,576)
assert len(field)==10
panel.prev.field_check(field)
rows=[dict(k=list(k),v=[str(F(x,Q)) for x in v]) for k,v in sorted(field.items())]
assert all(len(row['v'])==6 for row in rows)
obj=dict(scope='exact frozen H12 initial data',source_commit='1f98b388d81363e0680b3d82225e2a05ede5d031',case=case,h=str(panel.h),rows=rows)
raw=json.dumps(obj,sort_keys=True,default=str,indent=2)+'\n'
Path(sys.argv[2]).write_text(raw)
print('H12_FROZEN_INPUT',hashlib.sha256(raw.encode()).hexdigest(),json.dumps(obj,default=str),flush=True)
