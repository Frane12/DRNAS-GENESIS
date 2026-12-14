"""Targeted spatial refinement of seed 6602 with the same time step."""
from dns01 import simulate,compare,summary,dump
import json
from pathlib import Path
base=json.loads(Path('fresh.json').read_text())
ref=[r for r in base['rows'] if r['tag']=='s6602-n60-m50']
previous=ref
records=[]
pairs=[]
for n in [72,96]:
    fine=simulate(6602,.03,n,50)
    pairs.append(compare(previous,fine))
    records.extend(fine)
    previous=fine
dump('refine.json',dict(scope='seed 6602 spatial refinement only, T3',global_R3='OPEN',
     summary=summary(records),rows=records,pairs=pairs))
print('REFINED',[(p['a'],p['b'],p['delta_end']) for p in pairs],flush=True)
