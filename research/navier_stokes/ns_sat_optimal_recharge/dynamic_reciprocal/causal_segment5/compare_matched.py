"""Common accepted timestamps and Fourier-state errors. No extrapolation across gates."""
import numpy as np,json,argparse
from pathlib import Path
from scipy import fft
def fetch(d):
 return json.loads((Path(d)/'terminal.json').read_text())
def compare(a,b):
 A=fetch(a);B=fetch(b)
 R=[]
 for u in A['rows']:
  v=next((v for v in B['rows'] if abs(v['t']-u['t'])<1e-13),None)
  if v is None:continue
  # Numeric diagnostics at actual common accepted time
  e={'t':u['t'],'step_a':u['step'],'step_b':v['step']}
  for k in ('E','Z','P','D','H','Jprime','J_segment','Jr_segment'):
   e[k+'_abs']=abs(u[k]-v[k]);e[k+'_rel']=abs(u[k]-v[k])/max(abs(u[k]),abs(v[k]),1e-300)
  ua=np.load(Path(a)/f'state_{u["step"]:06d}.npz')['u'];ub=np.load(Path(b)/f'state_{v["step"]:06d}.npz')['u']
  if ua.shape[-1]>ub.shape[-1]:ua,ub=ub,ua
  m=ua.shape[-1];n=ub.shape[-1]
  if n!=m:
   ix=(fft.fftfreq(m,1/m).round().astype(int))%n
   tmp=np.zeros_like(ub);tmp[np.ix_(np.arange(3),ix,ix,ix)]=ua;ua=tmp
  k=fft.fftfreq(n,1/n).round();q=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
  for s in range(3):
   e[f'field_H{s}_rel']=float(np.sqrt(np.sum(q**s*np.sum(abs(ua-ub)**2,axis=0))/max(np.sum(q**s*np.sum(abs(ub)**2,axis=0)),1e-300)))
  R.append(e)
 return dict(a=a,b=b,reason_a=A['reason'],reason_b=B['reason'],actual_dt_a=A['dt'],actual_dt_b=B['dt'],steps_a=A['accepted_steps'],steps_b=B['accepted_steps'],time_a=A['time'],time_b=B['time'],rows=R,maxima={k:max(r[k] for r in R) for k in R[0] if k.endswith('_rel')})
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('a');p.add_argument('b');a=p.parse_args();print(json.dumps(compare(a.a,a.b),indent=2))
