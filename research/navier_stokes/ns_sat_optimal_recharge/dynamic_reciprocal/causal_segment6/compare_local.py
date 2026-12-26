"""Common accepted timestamps; reset only local ledger offsets at actual common anchor."""
import argparse, json
from pathlib import Path
import numpy as np
from scipy import fft
def fetch(d):return json.loads((Path(d)/'terminal.json').read_text())
def compare(a,b):
 A=fetch(a);B=fetch(b)
 pairs=[(u,v) for u in A['rows'] for v in B['rows'] if abs(u['t']-v['t'])<1e-13]
 assert pairs
 R=[];basea,baseb=pairs[0]
 for u,v in pairs:
  e={'t':u['t'],'step_a':u['step'],'step_b':v['step']}
  for k in ('E','Z','P','D','H','Jprime','J_segment','Jr_segment','energy_integral_segment'):
   x,y=u[k],v[k]
   if k in ('J_segment','Jr_segment','energy_integral_segment'):x-=basea[k];y-=baseb[k]
   e[k+'_a']=x;e[k+'_b']=y;e[k+'_abs']=abs(x-y);e[k+'_rel']=abs(x-y)/max(abs(x),abs(y),1e-300)
  ua=np.load(Path(a)/f'state_{u["step"]:06d}.npz')['u'];ub=np.load(Path(b)/f'state_{v["step"]:06d}.npz')['u']
  if ua.shape[-1]>ub.shape[-1]:ua,ub=ub,ua
  m=ua.shape[-1];n=ub.shape[-1]
  if n!=m:
   ix=(fft.fftfreq(m,1/m).round().astype(int))%n
   tmp=np.zeros_like(ub);tmp[np.ix_(np.arange(3),ix,ix,ix)]=ua;ua=tmp
  k=fft.fftfreq(n,1/n).round();q=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
  for s in range(3):e[f'field_H{s}_rel']=float(np.sqrt(np.sum(q**s*np.sum(abs(ua-ub)**2,axis=0))/max(np.sum(q**s*np.sum(abs(ub)**2,axis=0)),1e-300)))
  R.append(e)
 return dict(a=a,b=b,reason_a=A['reason'],reason_b=B['reason'],actual_dt_a=A['dt'],actual_dt_b=B['dt'],first_common_time=basea['t'],time_a=A['time'],time_b=B['time'],rows=R,maxima={k:max(r[k] for r in R) for k in R[0] if k.endswith('_rel')})
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('a');p.add_argument('b');a=p.parse_args();print(json.dumps(compare(a.a,a.b),indent=2))
