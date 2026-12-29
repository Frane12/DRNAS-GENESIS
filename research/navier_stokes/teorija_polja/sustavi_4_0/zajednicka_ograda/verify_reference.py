"""Direct check of the committed full reference fields and dense ledgers."""
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'work'))
from audit import budget
refs=json.loads((ROOT/'audit_cases.json').read_text())
for name,indices,band,typ in [
    ('witness_32_0.025',[0,120,960],[3,8],'same_active_control'),
    ('shear_64_0.02',[0,104,189],[2,8],'record_pair')]:
    x=budget(str(ROOT/'reference/raw'/name),indices,band)
    target=next(z for z in refs if z['base']=='out/'+name and z['type']==typ and z['M']==x['M'])
    for k in ('A','C','J','excess','lhs','gap','rho','LHS_A'):
        assert abs(x[k]-target[k])<=1e-11*max(1,abs(target[k])),(name,k,x[k],target[k])
    assert x['gap']>0 and min(x['split_gap'])>=-1e-10
    if name.startswith('witness'):
        assert x['excess']>0 and x['J']>0 and x['active_B']
    print(name, 'PASS', 'A=',x['A'],'LHS=',x['lhs'],'gap=',x['gap'])
