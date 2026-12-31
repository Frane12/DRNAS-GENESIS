"""Independent readback, alternate quadrature, hashes, signed terms and all records."""
import json,hashlib
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import simpson
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
ell=219/6725
def read(name):return json.loads((here/(name+'.json')).read_text())
cases={n:read(n) for n in ('B','half','C','shift')}
comparisons={}
for n,data in cases.items():
    a=np.genfromtxt(here/(n+'.csv'),names=True,delimiter=',')
    assert len(data['records'])==3
    assert data['max_abs_pointwise_closure']<1e-12 and data['max_abs_square_error']<1e-10
    assert np.min(a['chi'])>=0 and np.all(a['chi']<=(a['K']+a['B'])/4+1e-10)
    assert np.max(np.abs(a['chi']-a['K']*a['B']/(a['K']+a['B'])))<1e-10
    assert np.max(np.abs(a['logderiv']-a['a']+ell*a['b']+a['c']-a['defect']))<1e-12
    for r in data['records']:
        assert abs(r['log_closure'])<3e-8
        assert abs(r['end']-brentq(lambda x:CubicSpline(a['t'],a['Z'])(x)-2**(r['j']+1)*a['Z'][0],r['end']-.05,r['end']+.05))<2e-6
        grid=np.linspace(r['start'],r['end'],501)
        for key in ('a','b','c','defect','logderiv'):
            alt=simpson(CubicSpline(a['t'],a[key])(grid),x=grid)
            assert abs(alt-r[key])<1e-8,(n,r['j'],key,alt,r[key])
for n,m in (('B','half'),('half','C'),('B','shift')):
    comparisons[n+'_'+m]={key:max(abs(x[key]-y[key]) for x,y in zip(cases[n]['records'],cases[m]['records']))
                        for key in ('a','b','c','defect','log_change','end')}
assert max(comparisons['B_shift'].values())<1e-11
assert comparisons['B_half']['a']<1e-7 and comparisons['half_C']['a']<1e-7
assert cases['C']['max_full_NS_residual']<cases['half']['max_full_NS_residual']
geometry={n:np.genfromtxt(here/(n+'_geometry.csv'),names=True,delimiter=',') for n in cases}
for n,g in geometry.items():
    raw=np.genfromtxt(here/(n+'.csv'),names=True,delimiter=',')
    assert np.max(abs(g['chi']-raw['chi']))<1e-10
    assert np.max(abs(g['chi']-g['removed']-g['chi_star']))<1e-10
    assert np.all(g['chi_star']>=0) and np.all(g['removed']>=0)
    assert np.all(g['eigmin']>=0)
    assert np.max(abs(g['q_dot_u']-4*raw['L4']))<1e-10
assert np.max(abs(geometry['B']['ratio']-geometry['shift']['ratio']))<1e-11
assert np.max(abs(geometry['B']['ratio']-geometry['half']['ratio']))<1e-7
assert np.max(abs(geometry['half']['ratio']-geometry['C']['ratio']))<1e-5
from fractions import Fraction
for row in read('exact_audit')['fourier_examples']:
    assert Fraction(row['chi'])-Fraction(row['gram_removed'])==Fraction(row['chi_star'])
counts=read('gram_counter')['results']
assert all(x['removed_fraction']<.1*y['removed_fraction'] for y,x in zip(counts,counts[1:]))
assert read('scalar_counter')['all_scalar_checks']=='PASS'
assert all(v=='PASS' for v in read('pointwise_symbolic').values())
assert read('material_symbolic')['material_q']=='PASS'
saddle_names=('saddle128','saddle256','saddlehalf','saddle384','saddleshift','saddleamplitude')
saddle={n:read(n) for n in saddle_names}
for n,s in saddle.items():
    raw=np.genfromtxt(here/(n+'.csv'),names=True,delimiter=',')
    assert len(s['records'])==2 and s['min_J']>0
    assert all(abs(r['balance_error'])<2e-8 and r['X']>=r['Mlower'] for r in s['records'])
    for r in s['records']:
        grid=np.linspace(r['start'],r['end'],501)
        R=raw['Z'][0]*2**r['j']
        integral=simpson(CubicSpline(raw['tau'],raw['Ztau'])(grid),x=grid)/R
        assert abs(integral-1)<2e-8
        assert max(raw['tail'][raw['tau']<=r['end']])<1.01
for k in ('end','normalized_signed_J','X'):
    base=np.array([r[k] for r in saddle['saddle256']['records']])
    for n,tol in (('saddlehalf',1e-8),('saddle384',1e-8),('saddleshift',1e-10)):
        val=np.array([r[k] for r in saddle[n]['records']])
        assert max(abs((val-base)/base))<tol,(n,k,base,val)
assert saddle['saddle128']['max_relative_NS_residual']>1
assert saddle['saddle384']['max_relative_NS_residual']<1e-6
assert saddle['saddleamplitude']['records'][0]['normalized_signed_J']>3*saddle['saddlehalf']['records'][0]['normalized_signed_J']
assert all(read('exact_audit')['symbolic'][x]==y for x,y in {'d':'269/300','gamma':'454/269','ell':'219/6725','eta':'8/225','beta':'149/25','threshold':'408611/5625'}.items())
assert set(read('triad_symbolic').values())>={'PASS'}
assert read('saddle_symbolic')['initial_Z']=='3*A**2/4 + a**2/2'
files=sorted([p for p in here.glob('*') if p.suffix in {'.csv','.py','.json','.md'} and p.name not in {'audit.json','README.md'}]+[here.parent/'theta/evolve.py',here.parent/'h_regeneration/spectral.py',here.parent/'pressure_triad/exact.py'])
out={'result':'PASS','comparisons':comparisons,'saddle_coarse_residual':'FAIL, retained',
     'sha256':{str(p.relative_to(here.parent)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
     'note':'Pass checks finite Galerkin data only. Full NS residual retained.'}
(here/'audit.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS: exact algebra and Gram, 12 records, signed ledger, dt/2, spatial refinement and shifted grid')
print(json.dumps(comparisons,indent=2))
