"""Independent endpoint consistency check for I_b on an all-active numerical chain.

For exact smooth dynamics, L=log(Z U) satisfies L'=2 nu (Z/U)(chi-1).
If chi>1 throughout, I_b=G1(t)-G1(0)+L(t)-L(0). Discrete checks are not
continuous-time enclosures. Use only a chain whose step diagnostics stay active.
"""
import argparse
import csv
import pathlib
import numpy as np

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('history', type=pathlib.Path,help='NPZ checkpoint or primary diagnostic CSV')
p.add_argument('--csv',type=pathlib.Path,help='Optional output of endpoint residual by sample')
a=p.parse_args()
if a.history.suffix=='.npz':
    with np.load(a.history,allow_pickle=False) as d:
        keys=list(d['keys']); rows=d['rows']
else:
    with a.history.open() as f:
        reader=csv.reader(f);keys=next(reader);rows=np.array([[float(x) for x in line] for line in reader])
v={key:rows[:,i] for i,key in enumerate(keys)}
assert np.all(v['U']>0) and np.all(v['Z']>0)
assert np.all(v['chi']>1), 'Active-only formula cannot be applied across a sampled inactive sector.'
assert np.all(np.diff(v['t'])>0), 'Duplicate or non-monotone times'
L=np.log(v['U']*v['Z']); exact=v['G1']-v['G1'][0]+L-L[0]
res=v['Ib']-exact
print('samples:',len(rows),'min_sample_chi:',float(np.min(v['chi'])))
print('max_abs_endpoint_residual:',float(np.max(np.abs(res))))
print('final_Ib:',float(v['Ib'][-1]),'final_endpoint_formula:',float(exact[-1]),'final_residual:',float(res[-1]))
if a.csv:
    np.savetxt(a.csv,np.column_stack([v['t'],v['chi'],v['Ib'],exact,res]),delimiter=',',header='t,chi,Ib_trapezoid,Ib_active_endpoint,residual',comments='',fmt='%.17g')
