"""Finite reporting consistency only; no continuum certificate."""
import argparse,csv,json,math
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('lane',type=Path);p.add_argument('--complete',action='store_true')
a=p.parse_args();d=a.lane
def rows(f):
 with (d/f).open() as h:return list(csv.DictReader(h))
cfg=json.loads((d/'run.json').read_text())
g=rows('global.csv');s=rows('signed.csv');steps=rows('steps.csv')
assert g and s and abs(float(g[0]['E'])-.5)<1e-12
assert cfg['reference_initial_max_abs']<1e-14
for row in g:
 x={k:float(row[k]) for k in ('H','D','P','tail_D','tail_Z','R','E','Z')}
 assert all(math.isfinite(v) for v in x.values())
 assert abs(x['H']-(x['P']-x['D']))<1e-11
 assert abs(x['R']-x['P']/x['D'])<1e-11
 assert (row['eligible']=='True')==(x['tail_D']<=.05 and x['tail_Z']<=.01)
for row in s:
 vals={k:float(v) for k,v in row.items()}
 assert all(math.isfinite(v) for v in vals.values())
 assert abs(vals['full_stock_rate']-sum(vals[k] for k in ('pressure','mixed_C','vector_heat','longitudinal_heat','record_normalizer')))<1e-10
 assert abs(vals['projected_rate']-vals['full_eulerian_rate']-vals['signed_projection_defect'])<1e-10
 assert abs(vals['full_stock_rate']-vals['full_eulerian_rate']-vals['quadrature_defect'])<1e-10
for row in steps:
 dt=float(row['dt']);assert dt>0 and dt<=cfg['dt_factor']*min(cfg['max_dt'],float(row['advective_limit']),float(row['diffusive_limit']))+1e-12
if a.complete:
 assert cfg['termination']=='horizon'
 assert steps and int(steps[-1]['step'])==cfg['nsteps'] and abs(float(g[-1]['t'])-cfg['configured_T'])<1e-12
 assert all(int(b['step'])==int(c['step'])+1 for c,b in zip(steps,steps[1:]))
 if not cfg.get('initial_native_checkpoint'):assert len(steps)==cfg['nsteps']
bad=next((k for k,r in enumerate(g) if r['eligible']=='False'),len(g))
cross=[dict(t0=float(x['t']),t1=float(y['t']),direction='up' if float(y['H'])>0 else 'down',both_tail_eligible=x['eligible']==y['eligible']=='True') for x,y in zip(g,g[1:]) if (float(x['H'])>0)!=(float(y['H'])>0)]
print(json.dumps(dict(gate='FINITE_NUMERICAL_LOG_CONSISTENCY',status=cfg['termination'],samples=len(g),signed_samples=len(s),steps=len(steps),crossings=cross,tail_eligible_prefix_through=g[bad-1]['t'] if bad else None,last=g[-1],nonpositive_saved=sum(float(r['H'])<=0 for r in g),peak_rss_mib=cfg.get('peak_rss_mib')),indent=2))
