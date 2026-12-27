"""Compare a frozen forecast CSV against completed checkpoint samples; no refit."""
import argparse
import pathlib
import numpy as np

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('history',type=pathlib.Path,help='NPZ numerical checkpoint, or CSV full history')
p.add_argument('--forecast',type=pathlib.Path,default=pathlib.Path(__file__).with_name('N192_FORECAST_350.csv'))
p.add_argument('--output',type=pathlib.Path,required=True)
a=p.parse_args()
if a.history.suffix=='.npz':
    with np.load(a.history,allow_pickle=False) as d:
        keys=list(d['keys']); rows=d['rows']
    hist={k:rows[:,i] for i,k in enumerate(keys)}
else:
    rows=np.genfromtxt(a.history,delimiter=',',names=True)
    hist={k:rows[k] for k in rows.dtype.names}
f=np.genfromtxt(a.forecast,delimiter=',',names=True)
assert np.all(np.diff(hist['t'])>0)
out=[]
for r in f:
    t=r['t']; idx=np.where(np.abs(hist['t']-t)<1e-8)[0]
    if len(idx)==0: continue
    assert len(idx)==1
    j=int(idx[0]); assert abs(hist['t'][j]-hist['t'][j-1]-.06)<1e-8
    actual=[hist[k][j] for k in ('aug','Y','Z','tail')]
    inc=[hist[k][j]-hist[k][j-1] for k in ('S','Ib','aug')]
    pred=[r[k] for k in ('aug_model','Y_model','Z_model')]
    out.append([t,*actual,*inc,*pred,r['delta_aug_model'],actual[0]-pred[0],actual[1]-pred[1],actual[2]-pred[2]])
if not out: raise ValueError('No common samples')
a0=np.array(out)
np.savetxt(a.output,a0,delimiter=',',header='t,aug_actual,Y_actual,Z_actual,tail_actual,delta_S_actual,delta_Ib_actual,delta_aug_actual,aug_model,Y_model,Z_model,delta_aug_model,aug_error,Y_error,Z_error',comments='',fmt='%.12g')
print('matched',len(a0),'max_abs_aug_err',np.max(abs(a0[:,12])),'aug_rmse',np.sqrt(np.mean(a0[:,12]**2)))
neg=np.flatnonzero(a0[:,7]<0)
print('first sampled negative increment ends at',a0[neg[0],0] if len(neg) else 'not observed')
print('max matched aug sample',a0[np.argmax(a0[:,1]),:2])
for r in a0: print('t %.2f actual %.6f forecast %.6f error %+.6f delta %+.6f Y %.6f Z %.6f tail %.3e'%(r[0],r[1],r[8],r[12],r[7],r[2],r[3],r[4]))
