"""Read the saved histories, compare time/space/shift and recompute the signed integrals."""
from pathlib import Path
from fractions import Fraction
import hashlib,json
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
def read(name):return json.loads((here/(name+'.json')).read_text())
names=['A','B','half','C','shift']
rows={n:read(n) for n in names}
def maxdiff(a,b,key):return max(abs(x[key]-y[key]) for x,y in zip(rows[a]['records'],rows[b]['records']))
keys='end Y P PPP old cross PFF D Dp Df'.split()
diff={a+'_'+b:{k:maxdiff(a,b,k) for k in keys} for a,b in
        [('A','B'),('B','half'),('half','C'),('B','shift')]}
assert max(diff['B_shift'].values())<1.e-10
assert diff['B_half']['end']<1.e-6 and diff['half_C']['end']<1.e-6
def audit(n,x):
    data=np.genfromtxt(here/(n+'.csv'),names=True,delimiter=',')
    t=data['t']
    assert np.all(np.diff(t)>0)
    assert len(x['records'])==3
    assert x['max_error_theta_Z']<1e-10 and x['max_error_theta_Y']<1e-10
    assert max(x['maxima'][key] for key in ['passive','res','rhs','longitudinal'])<1e-10
    start=0.
    quad={}
    for j,r in enumerate(x['records']):
        R=2**j*data['Z'][0]
        i=np.flatnonzero(data['Z']>=2*R)[0]
        stop=brentq(lambda a:CubicSpline(t,data['Z'])(a)-2*R,t[i-1],t[i])
        assert abs(stop-r['end'])<2.e-6
        assert np.min(data['Y'][1:i+1])>0
        assert abs(r['Y']-1)<1.e-6
        assert abs(r['Y']-r['P']+r['D']-r['other'])<1.e-11
        assert abs(r['P']-r['PPP']-r['old']-r['cross'])<1.e-11
        assert r['half_test']=='FAIL' and r['PPP']<.5*r['P']
        grid=np.linspace(start,stop,501)
        for key in keys[1:]:
            b=CubicSpline(t,data[key if key=='Y' else key+str(j)])
            error=abs(simpson(b(grid),x=grid)/R-r[key])
            quad[key]=max(quad.get(key,0),error)
        start=stop
    assert max(quad.values())<2.e-6
    return dict(other_hit_and_quadrature=quad,old_fraction=x['records'][-1]['old']/x['records'][-1]['P'])
tests={n:audit(n,x) for n,x in rows.items()}
a=read('cycles')
for x in a:
    tab=np.loadtxt(here/('cycles_'+str(x['dt'])+'.csv'),delimiter=',',skiprows=1)
    assert np.max(abs(tab[:,2]+tab[:,3]-tab[:,4]))<1e-12
    assert abs(sum(np.maximum(tab[:,2],0))/sum(tab[:,5])-x['chi'])<1e-12
    assert abs(sum(tab[:,1])-x['direct'])<1e-12
    assert abs(sum(abs(tab[:,1]-tab[:,4]))-x['grouped_error'])<1e-12
for key in ['absolute_complex_error','grouped_error']:
    for x,y in zip(a,a[1:]):assert 3.9<x[key]/y[key]<4.1
for idx,x in enumerate(read('exact')):
    assert all(Fraction(v)>0 for k,v in x.items() if k!='DP(U)[B2]')
    assert (Fraction(x['DP(U)[B2]'])>0)==bool(idx)
paths=sorted([p for p in here.glob('*') if p.suffix in {'.csv','.py','.json','.md'} and p.name not in {'audit.json','README.md'}]+
             [here.parent/'theta'/(x+'.csv') for x in names[:-1]]+
             [here.parent/'theta/evolve.py',here.parent/'h_regeneration/spectral.py'])
manifest={str(p.relative_to(here.parent)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
out=dict(sha256=manifest,comparison=diff,replay=tests,half_test_failed=15,
    max_balance_error=max(abs(r['Y']-1) for x in rows.values() for r in x['records']))
(here/'audit.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS: replay, exact signs, kernel, grouping and 15 retained FAILs')
print(json.dumps(diff,indent=1))
print(out['max_balance_error'],tests['C'])
