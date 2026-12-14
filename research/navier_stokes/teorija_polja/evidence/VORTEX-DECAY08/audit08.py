"""Recheck finite cuts, doubling times and integrated rates. No endpoint inference."""
from pathlib import Path
import json,csv
import numpy as np
from scipy.integrate import simpson
runs={'coarse':'24-108-18-0.001-0.025','medium':'36-144-30-0.001-0.025','fine':'48-192-48-0.001-0.025',
      'half':'36-144-30-0.001-0.0125','shear':'18-144-6-0.0-0.025'}
def load(k):return json.loads(Path('run08-'+runs[k]+'.json').read_text())['rows']
def col(r,key):return np.array([a[key] for a in r])
def summary(r):
    t,y,e,p,d,a,b,z,loss=[col(r,k) for k in ['t','Y','E','P','visc','amp','B','efficiency','viscosity_fraction']]
    assert np.all(np.diff(e)<0) and np.all(a>0)
    assert np.max(abs(a*z*y-p))<1e-10
    assert np.max(abs(a*loss*y-d))<1e-10
    idx=[np.flatnonzero(y>=y[0]*2**i)[0] for i in range(5)]
    def at(j):return {k:r[j][k] for k in ('t','Y','E','amp','efficiency','viscosity_fraction','profile','profile_high','Q','B','R2')}
    panels=[]
    for i,j in zip(idx,idx[1:]):
        s=slice(i,j+1)
        integ=lambda x:float(simpson(x[s],x=t[s]))
        dtau=integ(a)
        logy=np.log(y[j]/y[i])
        m=integ(z*a);l=integ(loss*a)
        panels.append(dict(first_sample=at(j),dtau=dtau,mean_production=m/dtau,mean_loss=l/dtau,
           observed_log_ratio=logy,log_residual=abs(logy-2*(m-l)),energy_drop=e[i]-e[j],
           energy_residual=abs(e[i]-e[j]-.00075*integ(y)),relative_drop=1-e[j]/e[i],
           integrated_radial_bound=integ(col(r,'mean_rate')),integrated_simple_bound=integ(col(r,'cap'))))
        assert panels[-1]['log_residual']<5e-6
        assert panels[-1]['energy_residual']<1e-7
    check=[v for v in r if 'widths' in v]
    for v in check:
        for x in v['widths']:
            assert x['leak']<=1. and (x['prev'] is None or x['prev']>1.)
    return dict(panels=panels,latest=at(-1),initial=at(0),to_fourth_energy_fraction=1-e[idx[-1]]/e[0],
         max_X_edge_to_9=max(v['Xedge'] for v in r if v['t']<=9),max_X_edge=max(col(r,'Xedge')),
         axes_at_9=next(v['widths'] for v in check if v['t']==9),axes_at_12=check[-1]['widths'],
         min_gap=min(col(r,'mean_rate')-col(r,'dY')/y),n=len(r))
def compare(r,s):
    if len(r)>len(s):r,s=s,r
    s=s[::(len(s)-1)//(len(r)-1)]
    t=col(r,'t');assert np.allclose(t,col(s,'t'))
    return {str(end):{k:max(abs(col(r,k)-col(s,k))[t<=end])for k in ['Y','B','efficiency','profile','profile_high','amp','X']}for end in [9,12]}
raw={k:load(k)for k in runs}
out=dict(periodic_means=True,sampled=True,nu=.00075,runs={k:summary(r)for k,r in raw.items()},
      convergence={p+'_'+q:compare(raw[p],raw[q]) for p,q in [('coarse','fine'),('medium','fine'),('medium','half')]})
assert out['convergence']['medium_fine']['9']['Y']<2e-7
assert out['convergence']['medium_half']['9']['Y']<2e-6
Path('audit08.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
with open('records08.csv','w',newline='') as f:
    fields=['t','Y','E','P','visc','X','amp','efficiency','viscosity_fraction','profile','profile_high','B','mean_rate','cap']
    w=csv.writer(f,lineterminator='\n');w.writerow(fields)
    for r in raw['fine'][::2]:w.writerow([format(r[k],'.11g') for k in fields])
print(json.dumps(out['runs']['fine'],indent=2))
print(out['convergence'])
