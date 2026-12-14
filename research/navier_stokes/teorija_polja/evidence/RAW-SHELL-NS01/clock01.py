"""Calibrate coverage of the intrinsic time variable on a low-amplitude control."""
import numpy as np
from dns01 import simulate, dump

def clock(rr):
    ts=np.array([r['t'] for r in rr])
    def cumulative(key):
        y=np.array([r[key] for r in rr])
        return np.r_[0.,np.cumsum(np.diff(ts)*(y[1:]+y[:-1])/2)]
    sigma=cumulative('rate')
    q=cumulative('cost')
    assert np.all(np.diff(sigma)>0)
    # Linear in intrinsic time on each quadrature cell. Optimize both endpoints
    # for the NONNEGATIVE interpolated cost, not the underlying continuous fields.
    knots=np.unique(np.clip(np.r_[sigma,sigma+1],0,sigma[-1]))
    costs=np.interp(knots,sigma,q)-np.interp(np.maximum(0,knots-1),sigma,q)
    return dict(tag=rr[0]['tag'],sigma=float(sigma[-1]),full_sample_ends=int((sigma>=1).sum()),
                max_cost_interpolated=float(max(costs)),full_available=bool(sigma[-1]>=1),
                r0=rr[0]['r'],rmax=max(x['r'] for x in rr),
                defect=max(x['defect'] for x in rr),min_margin=min(x['margin'] for x in rr))

if __name__=='__main__':
    runs=[simulate(6601,.04,48,m,scale=1/32) for m in (50,100)]
    controls=[clock(rr) for rr in runs]
    assert all(r['full_available'] for r in controls)
    dump('clock.json',dict(scope='weak periodic control for time coverage only',global_R3='OPEN',
         summary=controls,rows=sum(runs,[])))
    print('CLOCK',controls,flush=True)
