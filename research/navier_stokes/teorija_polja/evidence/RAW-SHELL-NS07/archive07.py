"""New square/force diagnosis of original hash-checked FT31-J fields, no DNS."""
import argparse,json,sys
from pathlib import Path
import numpy as np
from check07 import Grid,row,exact
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'RAW-SHELL-NS06'))
from archive06 import load
p=argparse.ArgumentParser();p.add_argument('--root',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
rows=[]
for tag,n in [('n96fine',96),('n128fine',128)]:
 g=Grid(n)
 for t,nu,v in load(a.root,tag):
  assert np.max(abs(v-g.proj(v)))<1e-10
  for K in (4,6,8):rows.append(dict(t=t,n=n,nu=nu,**row(g,v,K,nu)))
  print('NS07_STATE',tag,t,flush=True)
assert len(rows)==48
out=dict(scope='sampled T3 archived full nonlinear fields, not new evolution or R3 proof',exact_checks=exact(),nrows=len(rows),max_defect=max(r['defect'] for r in rows),max_full_defect=max(r['full_defect'] for r in rows),max_stress_ratio=max(r['stress_ratio'] for r in rows),max_force_ratio=max(r['force_ratio'] for r in rows),positive_net=sum(r['net']>0 for r in rows),max_P=max(r['P'] for r in rows),rows=rows)
a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print('NS07_FINAL',json.dumps({k:v for k,v in out.items() if k!='rows'}),flush=True)
