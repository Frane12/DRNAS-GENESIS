"""Finite accepted-snapshot time integration; no invented states or exact quadrature claim."""
from pathlib import Path
import json,csv,math
from collections import defaultdict
p=Path(__file__).parent
rows=[]
for f in sorted((p/'full_mixed_outputs').glob('*.json')):
 if not f.stat().st_size:continue
 a=json.loads(f.read_text());lane=a['path'].split('/')[0]
 meta=json.loads((p/a['path']).with_suffix('.json').read_text())['row']
 row=dict(lane=lane,step=meta['step'],H=meta['H'],J_segment=meta['J_segment'],energy_integral_segment=meta['energy_integral_segment'],**{k:v for k,v in a.items() if not isinstance(v,dict)},**{k+'_rem_visc':v for k,v in a['remaining_visc_terms'].items()})
 rows.append(row)
rows.sort(key=lambda r:(r['lane'],r['t']))
with (p/'full_mixed_audit.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
lanes=defaultdict(list)
for r in rows:lanes[r['lane']].append(r)
keys=['visc_d','mixed_visc_pair','remaining_visc_after_quarter','pure_strain_rem_visc','pure_pressure_rem_visc','cross_gradient_rem_visc','cross_pressure_rem_visc','cross_strain_rem_visc']
def integration(label,x):
 if len(x)<2:return None
 out=[];cum={k:0. for k in keys};last=x[0]
 for r in x[1:]:
  dt=r['t']-last['t'];assert dt>0
  q={k:dt*(last[k]+r[k])/2 for k in keys}
  for k in keys:cum[k]+=q[k]
  dF=r['F0']-last['F0']
  N=dF+q['visc_d']-q['mixed_visc_pair']
  Nr=dF+q['remaining_visc_after_quarter']
  out.append(dict(lane=label,t0=last['t'],t1=r['t'],dt=dt,F0_delta=dF,N_nonvisc_interval=N,N_after_quarter_interval=Nr,remaining_visc_interval=q['remaining_visc_after_quarter'],source_rate=Nr/dt,reaction_rate=q['remaining_visc_after_quarter']/dt,reaction_source_ratio=q['remaining_visc_after_quarter']/Nr if Nr!=0 else math.nan,**{k+'_integral':v for k,v in q.items()}))
  last=r
 return dict(label=label,t0=x[0]['t'],t1=x[-1]['t'],count=len(x),F0_delta=x[-1]['F0']-x[0]['F0'],Qp_delta=x[-1]['Qp']-x[0]['Qp'],joint_gradient_growth=x[-1]['gradient_B0_norm2']/x[0]['gradient_B0_norm2'],remaining_reaction_growth=x[-1]['remaining_visc_after_quarter']/x[0]['remaining_visc_after_quarter'],source_rate_growth=out[-1]['source_rate']/out[0]['source_rate'],reaction_source_ratio_first=out[0]['reaction_source_ratio'],reaction_source_ratio_last=out[-1]['reaction_source_ratio'],remaining_visc_min=min(r['remaining_visc_after_quarter'] for r in x),mixed_m_max=max(r['mixed_visc_pair'] for r in x),integrals=cum,Nremain_net=x[-1]['F0']-x[0]['F0']+cum['remaining_visc_after_quarter'],intervals=out)
results={}
for k,x in lanes.items():
 r=integration(k,x)
 if r:results[k]=r
if all(k in lanes for k in ('N192_cont','N224_local','N224_forward')):
 c=[r for r in lanes['N192_cont'] if r['t']<=.06645+1e-14]+[r for r in lanes['N224_local'] if r['t']>.06645+1e-14]+[r for r in lanes['N224_forward'] if r['t']>.06723+1e-14]
 if len(c)>1:results['nonoverlap_refined_history']=integration('nonoverlap_refined_history',c)
# Compare same actual anchor and common times, local time/spatial scope only.
compare={}
for a,b in [('N192_cont','N192_half_local'),('N192_half_local','N224_local')]:
 if a not in lanes or b not in lanes:continue
 ds=[]
 for u in lanes[a]:
  for v in lanes[b]:
   if abs(u['t']-v['t'])<1e-13:
    d={'t':u['t']}
    for k in ['F0','Qp','gradient_B0_norm2','visc_d','mixed_visc_pair','remaining_visc_after_quarter','strain_fourth','pressure_Pprime']:
     d[k+'_rel']=abs(u[k]-v[k])/max(abs(u[k]),abs(v[k]),1e-300)
    ds.append(d)
 if ds:compare[a+'__'+b]=dict(rows=ds,maxima={k:max(r[k] for r in ds) for k in ds[0] if k.endswith('_rel')})
(p/'full_mixed_integration.json').write_text(json.dumps(dict(qualification="trapezoid of exact polynomial snapshot diagnostics; cumulative nonviscous source via exact endpoint heat identity, quadrature numerical; no overlap or invented history",lanes=results,comparison=compare),indent=2))
for k,a in results.items():
 print(k, {i:a[i] for i in ('t0','t1','count','F0_delta','Qp_delta','joint_gradient_growth','remaining_reaction_growth','source_rate_growth','reaction_source_ratio_first','reaction_source_ratio_last','remaining_visc_min','mixed_m_max','Nremain_net')})
