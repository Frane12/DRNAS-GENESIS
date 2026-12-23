"""Checked sampled cutoff; signed B stock ledger with normalizer separate."""
import argparse,csv,json,math,sys
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('lane',type=Path);p.add_argument('--complete',action='store_true'); a=p.parse_args()
def rows(n):
 with (a.lane/n).open() as f:return list(csv.DictReader(f))
m=json.loads((a.lane/'run.json').read_text());g=rows('global.csv');s=rows('signed.csv');steps=rows('steps.csv')
assert g and s and m['stop_on_tail']
eligible=lambda r:float(r['tail_D'])<=.05 and float(r['tail_Z'])<=.01
assert all(eligible(r)==(r['eligible']=='True') for r in g)
assert all(eligible(r) for r in g[:-1])
for st in steps:
 dt=float(st['dt']);assert dt>0 and dt<=m['dt_factor']*min(m['max_dt'],float(st['advective_limit']),float(st['diffusive_limit']))+1e-12
if a.complete:
 assert m['termination'] in ('horizon','tail_gate')
 assert (m['termination']=='tail_gate')==(not eligible(g[-1]))
 if m['termination']=='horizon':assert abs(float(g[-1]['t'])-m['configured_T'])<1e-12
 assert float(s[-1]['t'])==float(g[-1]['t'])
 assert len(steps)==m['nsteps'] and (not steps or abs(float(steps[-1]['t'])-float(g[-1]['t']))<1e-10)
S=[]
for r in s:
 vals={k:float(v) for k,v in r.items()}; W=vals['W'];M=vals['M']
 assert all(math.isfinite(v) for v in vals.values()) and W>0 and M>0
 k=vals['Bstock']; norm=vals['record_normalizer']; gphys=sum(vals[n] for n in ('pressure','mixed_C','vector_heat','longitudinal_heat'))
 assert abs(k-W**(1/3)*M**(-1.5))<1e-10
 assert abs(norm+1.5*k*vals['H_record']/M)<1e-10
 assert abs(gphys+norm-vals['full_stock_rate'])<1e-10
 assert abs(vals['projected_rate']-vals['signed_projection_defect']-vals['full_eulerian_rate'])<1e-10
 assert abs(vals['full_stock_rate']-vals['full_eulerian_rate']-vals['quadrature_defect'])<1e-10
 # log K=log raw B^(1/3)−1.5logM. Raw physical rate from the same material budget.
 raw=W**(1/3); scale=M**1.5
 S.append(dict(t=vals['t'],raw_B=raw,record_multiplier=1/scale,Bstock=k,physical_normalized_rate=gphys,
               magnitude_heat=2*vals['longitudinal_heat'],direction_heat=vals['vector_heat']-vals['longitudinal_heat'],
               raw_material_rate=scale*gphys,record_normalizer=norm,full_eulerian_physical_rate=vals['full_eulerian_rate']-norm,
               projected_physical_rate=vals['projected_rate']-norm,pressure=vals['pressure'],mixed_C=vals['mixed_C'],
               vector_heat=vals['vector_heat'],longitudinal_heat=vals['longitudinal_heat'],
               signed_projection_defect=vals['signed_projection_defect'],quadrature_defect=vals['quadrature_defect'],
               eligible=eligible(r)))
p0=S[0]; p1=next((x for x in reversed(S) if x['eligible']),None)
decomp=None
if p1:
 rb=math.log(p1['raw_B']/p0['raw_B']); rm=math.log(p1['record_multiplier']/p0['record_multiplier'])
 lk=math.log(p1['Bstock']/p0['Bstock']);assert abs(lk-rb-rm)<1e-11
 decomp=dict(t=p1['t'],delta_log_raw=rb,delta_log_multiplier=rm,delta_log_Bstock=lk)
cross=[dict(t0=float(x['t']),t1=float(y['t']),both_tail_eligible=eligible(x) and eligible(y)) for x,y in zip(g,g[1:]) if float(x['H'])>0>=float(y['H'])]
print(json.dumps(dict(termination=m['termination'],last=g[-1],nonpositive_count=sum(float(x['H'])<=0 for x in g),downcross_brackets=cross,
      last_eligible=next((x for x in reversed(g) if eligible(x)),None),eligible_stock_log_decomposition=decomp,signed_stock=S),indent=2))
