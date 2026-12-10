"""Summarize actual signed tail costs and distinguish sampled records from an entire interval."""
import csv
import json
import math
from pathlib import Path
import numpy as np

def load(path):
    x=np.genfromtxt(path,delimiter=',',names=True)
    return np.atleast_1d(x)

def windows(t,active):
    idx=np.flatnonzero(active)
    if not len(idx):
        return []
    groups=np.split(idx,np.flatnonzero(np.diff(idx)>1)+1)
    return [[float(t[g[0]]),float(t[g[-1]])] for g in groups]

def stats(x,nu):
    z=x['Z'];v=nu*x['Q'];t=x['t'];b=x['b_ref']/2
    rec=(z==np.maximum.accumulate(z))&(x['W']>v)
    reserve=b*z*(1-x['two_positive_weight'])
    sig=x['tail_half']-x['det_negative']/v
    paid=sig-reserve/v
    L=1+np.maximum(0.,np.log(z/z[0]))
    rate=(x['W']-v)/(b*z)
    allowed=x['holder_half']-(x['det_negative']+reserve)/v
    C=np.maximum(0.,paid-1)*v
    return dict(T=float(t[-1]),samples=len(t),record_samples=int(sum(rec)),max_Qtail=float(max(x['qtail'])),
                max_signed=float(max(sig[rec])),max_signed_with_reserve=float(max(paid[rec])),
                positive_residual_samples=int(sum(rec&(paid>1))),max_holder_with_reserve=float(max(allowed[rec])),
                initial_rate=float(rate[0]),pointwise_rate_max=float(max(rate[rec])),
                tail_windows_on_sampled_records=windows(t,rec&(paid>1)),actual_windows_on_sampled_records=windows(t,rec&(rate>1)),
                cost_trapezoid=float(np.trapezoid(C*rec/(z*L),t)),max_Qtail_first_012=float(max(x['qtail'][t<=.12+1.e-10])),
                max_Qtail_first_006=float(max(x['qtail'][t<=.006+1.e-10])))

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args()
    pairs={'tail48':.02,'tail72':.02,'longstress48':.005,'longstress72':.005,
           'packet64':.02,'packet96':.02,'packet128':.02}
    results={k:stats(load(a.root/k/'trace.csv'),nu) for k,nu in pairs.items() if (a.root/k/'summary.json').exists()}
    for n in (48,72):
        x=load(a.root/f'n{n}'/'trace.csv')
        other=load(a.root/f'tail{n}'/'trace.csv')
        for k in ('t','E','Z','Q','W','M_soft'):
            assert np.allclose(x[k],other[k],rtol=1.e-11,atol=1.e-11)
        rec=(x['Z']==np.maximum.accumulate(x['Z']))&(x['W']>.02*x['Q'])
        rows=[]
        for t in (0.,.05,.10,.20,.26,.50):
            i=int(np.argmin(abs(x['t']-t)))
            assert abs(x['t'][i]-t)<1.e-8
            rows.append(dict(t=t,record=bool(rec[i]),delta=float(x['delta'][i]),
                  axes_versus_vis=[float(x[f'axis_{j}'][i]/(.02*x['Q'][i])) for j in (1,2,3)],
                  eigenweights=[float(x[f'loc_weight_{j}'][i]) for j in (1,2,3)]))
        results[f'axes{n}']=rows
    a.out.write_text(json.dumps(results,indent=2)+"\n")
