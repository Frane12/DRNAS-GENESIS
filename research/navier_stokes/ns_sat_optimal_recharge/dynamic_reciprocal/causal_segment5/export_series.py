"""Export actual accepted outputs and local cumulative integrals across contiguous segments."""
from pathlib import Path
import csv,json
ROOT=Path(__file__).parent
def read(p):return json.loads(p.read_text())
paths={
 "N128":[("N128","terminal.json"),("N128gate","terminal.json")],
 "N128_half":[("N128half","terminal.json"),("N128halfgate","terminal.json")],
 "N160":[("N160","terminal.json"),("N160forward","interrupted.json"),("N160forward2","terminal.json")],
}
combined=[]
for tag,segments in paths.items():
 offset={k:0. for k in ['J_segment','Jr_segment','energy_integral_segment']};last=None
 for name,filename in segments:
  d=read(ROOT/name/filename)
  if last is not None:assert abs(last-d['rows'][0]['t'])<1e-14
  for i,r in enumerate(d['rows']):
   if i==0 and last is not None:continue
   combined.append(dict(lane=tag,segment=name,dt=d['dt'],**r,J_after_t045=offset['J_segment']+r['J_segment'],Jr_after_t045=offset['Jr_segment']+r['Jr_segment'],energy_loss_after_t045=offset['energy_integral_segment']+r['energy_integral_segment']))
  last=d['rows'][-1]['t']
  for k in offset:offset[k]+=d['rows'][-1][k]
with (ROOT/'accepted_series.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=combined[0]);w.writeheader();w.writerows(combined)
files=list((ROOT/'raw_series_K20').glob('*.json'))+list(ROOT.glob('geom_*.json'))
raw=[]
for p in sorted(files):
 if not p.stat().st_size:continue
 d=read(p);raw.append(dict(file=str(p.relative_to(ROOT)),**{k:v for k,v in d.items() if k!='raw_terms'},**d['raw_terms']))
keys=list(dict.fromkeys(k for row in raw for k in row))
with (ROOT/'raw_series.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(raw)
manifests={}
for name,segments in paths.items():
 for folder,_ in segments:
  for p in (ROOT/folder).glob('state_*.json'):
   manifests[str(p.relative_to(ROOT))]=read(p)
(ROOT/'accepted_state_manifests.json').write_text(json.dumps(manifests,indent=2))
