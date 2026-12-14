import json
from pathlib import Path
p=Path(__file__).parent
def read(n): return json.loads((p/n).read_text())
s=read('summary.json')
m=read('results.json'); ctr=read('controls.json'); sh=read('shell_results.json'); cr=read('critical_results.json'); he=read('helical_results.json'); birth=read('birth_check.json')
assert len(m)==9 and len(ctr)==8 and sum(len(c['rows']) for c in m)+len(ctr)==35
assert len(sh['cases'])==9 and sum(len(c['rows']) for c in sh['cases'])+len(sh['controls'])==29
assert len(cr['cases'])==9 and cr['exact_cases']==1500
assert len(he['cases'])==9 and he['exact_cases']==2500
for x in [r for c in m for r in c['rows']]+ctr:
    scale=max(1.,abs(x['Fprime']),x['total_capacity'])
    assert max(x[k] for k in ('square_defect','f_defect','dp_defect','orthogonality','hidden_D','reconstruction','energy_orthogonality'))<1e-10*scale
for x in ctr[:2]: assert abs(x['Fprime']-x['expected_Pprime'])<1e-9
def fine(cases): return [c['rows'][-1] for c in cases if c['n']==32 and c['dt']==.0025]
for x,y in zip(fine(sh['cases']),s['shell']['finest_terminal']):
    assert abs(x['ratios']['shell_total']-y['shell_total'])<1e-6
for x,y in zip(fine(cr['cases']),s['critical']['finest_terminal']):
    assert abs(x['ratio']-y['ratio'])<1e-6
for x,y in zip(fine(he['cases']),s['helical']['finest_terminal']):
    assert abs(x['ratio_old']-y['ratio_old'])<1e-6
assert abs(birth['galerkin_initial_slope']-s['helical']['birth']['galerkin_initial_slope'])<1e-8
errs=[x['relative_error'] for x in birth['small_step_replay']]
assert len(errs)==3 and 0<errs[2]<errs[1]<errs[0]<.002
print('MODAL_RADIAL_HELICAL50_REPLAY_PASS',1500+2500,'finite rational checks; sampled T3 only')
