"""Reproducible checks and concise output. Assertions are numerical diagnostics, not PDE proofs."""
from fractions import Fraction as Q
import json,math
from pathlib import Path
import numpy as np
def read(p):return json.loads(Path(p).read_text())
e=Q(1,10); nu=Q(1,100)
rho2=2+(1+e)**2
growth=(1+3*e-nu*(3+(1+e)*(2+e)))/rho2
assert growth==Q(12469,32100)
# Coefficients of 4 c^2+3 c z+z^2, z=epsilon*d
assert (2**2,4*Q(3,4),Q(3,4)**2+Q(7,16))==(4,3,1)
for b in (Q(i,1000) for i in range(500,1001)):
    p=1+b+(b-Q(1,2))**2/b
    assert 9*b*b-2*b*(1+b)*p==(1-b)*(2*b-1)*(4*b+1)/2>=0
c=(36*math.pi)**(1/3)
r0=2*c*(math.sqrt(3)-1)/3
assert abs(.75*r0*r0+c*r0-(2/3)*c*c)<1.e-12
data=dict(example_log_derivative=str(growth),area_constant=c,rate_constant=2*c*c/9,
          velocity_constant=r0,particle_dt=.005,grids=[],direct_checks=read('refine04.json'))
for n,m,d in [(128,80,8),(192,96,10),(256,128,10)]:
    rows=read(f'material-{n}-{m}-{d}.json')
    grid=dict(cutoff_like=n,groups=[])
    for start,report in zip([136,52],rows['sets']):
        z=np.load(f'trace-{n}-{m}-{d}-{start}.npz')
        r=z['R'];t=z['T']
        assert np.allclose(t,np.arange(161)*.005) and np.all(r[start]>20)
        peak=(r[:101] if start==136 else r[100:]).max(axis=0)
        assert peak.max()<19 and len(peak)==report['n']
        assert abs(peak.max()-report['early' if start==136 else 'late']['peak']['max'])<1e-10
        a=r[136]/r[52]
        assert np.all(a>1) if start==136 else np.all(a<1)
        group=dict(t_select=float(t[start]),size=len(a),other_peak=float(peak.max()),
                   above_in_other={str(h):int((peak>h).sum()) for h in [12,16,17,18,19,20]},
                   geometric_ratio_026_to_068=float(np.exp(np.log(a).mean())),
                   median_026=float(np.median(r[52])),median_068=float(np.median(r[136])))
        if n>128:
            budget=next(row for row in read(f'work04-{n}.json') if abs(row['start']-t[start])<1e-9)
            assert len(a)==budget['size']
            mid=budget['windows'][3]
            assert abs(np.log(a).mean()-mid['measured_gain'])<1e-11
            assert all(abs(q['measured_gain']-q['stretch']-q['visc']-q['err_mean'])<1e-10 for q in budget['windows'])
            group['max_abs_log_balance_error']=max(q['abs_err_max'] for q in budget['windows'])
            group['budget_026_to_068']=mid
        grid['groups'].append(group)
    data['grids'].append(grid)
for check in data['direct_checks']:
    assert check['max_error_rho_shared_times']<1e-5 and check['other_interval_peak']<19
    assert check['max_round_trip_phase_error']<1e-8
Path('audit04.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
print('OK: rational identities, three spatial cutoffs, cohort selection, direct checks, two budgets')
