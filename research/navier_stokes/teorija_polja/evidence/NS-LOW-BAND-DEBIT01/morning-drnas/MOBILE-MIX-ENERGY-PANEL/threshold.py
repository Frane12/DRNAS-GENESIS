"""CSV-only classification by logged u_max²/Z. Not a continuum bound.
Validate exact logged max convention against saved raw and face-averaged fields.
Integrate with piecewise-linear rate and crossing of diagnostic ratio."""
import zipfile,json,re
from pathlib import Path
import pandas as pd,numpy as np
def integrate(t,r,j,threshold):
 q=r<=threshold;both=q[:-1]&q[1:];cross=q[:-1]^q[1:]
 dt=np.diff(t);v=.5*(j[:-1]+j[1:])*dt
 def find(x):return np.clip((threshold-r[:-1][x])/(r[1:][x]-r[:-1][x]),0,1)
 a=find(cross);j0=j[:-1][cross];j1=j[1:][cross]
 low=.5*(2*j0+(j1-j0)*a)*a*dt[cross]
 return float(v[both].sum()+np.sum(np.where(q[:-1][cross],low,v[cross]-low)))
results=[]
for x in json.load(open('native.json')):
 n=int(x['params']['N'])
 with zipfile.ZipFile(x['asset']['name']) as z:
  d=pd.read_csv(z.open('history.csv'),usecols=['k','t','u_max','enstrophy_mean','Y','J_plus_rate','energy_mean']).set_index('k')
  r=(d.u_max**2/d.enstrophy_mean).to_numpy();t=d.t.to_numpy();j=d.J_plus_rate.to_numpy()
  total=float(np.trapezoid(j,t))
  thresholds=[dict(lambda_=v,action=integrate(t,r,j,v),share=integrate(t,r,j,v)/total if total else 0.,fraction_positive_steps=float(np.mean(r[d.Y>0]<=v)) if np.any(d.Y>0) else None) for v in (.25,.5,1.,2.)]
  fields=[]
  for f in x['field_results']:
   raw=np.frombuffer(z.read(f['field']),dtype='<f4').reshape(4,n,n,n)[:3].astype(float)
   rawmax=float(np.sqrt(np.max(np.sum(raw*raw,axis=0))))
   centr=[.5*(raw[i]+np.roll(raw[i],1,2-i)) for i in range(3)]
   centermax=float(np.sqrt(np.max(sum(a*a for a in centr))))
   logmax=float(d.loc[f['k'],'u_max'])
   fields.append(dict(k=f['k'],t=f['t'],logged=logmax,raw_index=rawmax,centered=centermax,raw_diff=rawmax-logmax,center_diff=centermax-logmax))
  results.append(dict(asset=x['asset'],params=x['params'],thresholds=thresholds,field_max_checks=fields))
 print(n,x['params']['nu'],thresholds,'max_center_abs_error',max(abs(f['center_diff']) for f in fields),'max_raw_abs_error',max(abs(f['raw_diff']) for f in fields),flush=True)
Path('threshold.json').write_text(json.dumps(results,indent=2))
