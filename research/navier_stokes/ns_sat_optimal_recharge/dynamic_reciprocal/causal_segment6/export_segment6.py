from pathlib import Path
import csv,json
p=Path(__file__).parent
read=lambda f:json.loads(f.read_text())
# Do not compare/invent historical J; record exact local anchors.
rows=[]; manifests={}
for lane in ['N160','N160half_local','N192_local','N192_forward']:
 f=p/lane/'terminal.json'
 if not f.exists():continue
 a=read(f)
 for r in a['rows']:rows.append(dict(lane=lane,dt=a['dt'],anchor_t=a['rows'][0]['t'],**r))
 for q in (p/lane).glob('state_*.json'):manifests[str(q.relative_to(p))]=read(q)
with (p/'accepted_series.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(p/'accepted_state_manifests.json').write_text(json.dumps(manifests,indent=2))
out=[]
for q in sorted((p/'pressure_path_K26').glob('*.json')):
 if not q.stat().st_size:continue
 a=read(q);step=int(q.stem)
 row=dict(step=step,t=.051525+step*.000075,Dretained=a['Dretained'],raw_stock=a['positive_stock'],raw_dot=a['Rdot'],normalized_dot=a['normalized_Rdot'],geom_dot=a['Rdot']-a['component_derivatives']['vorticity'],**{f'{k}_dot':v for k,v in a['component_derivatives'].items()},**{f'pressure_L2_{k}':v for k,v in a['pressure_l2'].items()},**{f'pressure_split_{k}':v for k,v in a['pressure_split'].items()})
 out.append(row)
with (p/'pressure_path_K26.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
