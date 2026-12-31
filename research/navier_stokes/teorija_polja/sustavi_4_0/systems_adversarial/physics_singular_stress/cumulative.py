#!/usr/bin/env python3
"""Signed pressure/viscosity/convective ledger on the same recorded trajectory."""
import numpy as np, json, hashlib
from pathlib import Path
p=Path(__file__).parent
def split(v,t):
 # Piecewise linear integral, exact signed split of that interpolant (not PDE interval certification).
 dt=np.diff(t);a=v[:-1];b=v[1:];net=np.trapezoid(v,t)
 both=(a>=0)&(b>=0);cross=(a*b<0)
 pos=np.sum(dt[both]*(a[both]+b[both])/2)
 if np.any(cross):
  ap=np.maximum(a[cross],b[cross]); neg=np.minimum(a[cross],b[cross]);pos+=np.sum(dt[cross]*ap*ap/(2*(ap-neg)))
 return dict(net=float(net),positive=float(pos),negative=float(net-pos))
def windows(a,b=None):
 t=a['t'];R=a['P']/a['D'];j=int(np.argmax(R))
 end=len(t)-1
 hits=np.flatnonzero(a['Z']>=2*a['Z'][0]);h=int(hits[0]) if len(hits) else None
 points={'start_to_end':(0,end),'crest_to_end':(j,end)}
 if h is not None:
  points['crest_to_first_doubling']=(j,h)
  if h!=end:points['first_doubling_to_end']=(h,end)
 if b is not None:
  for tt in [.003,.005,.008,.012,.014,.016,.018,.02]:
   ii=np.flatnonzero(t<=tt); 
   if len(ii)>0 and t[-1]>=tt:points['start_to_last_sample_before_'+str(tt)]=(0,int(ii[-1]))
 out={}
 for name,(i,j) in points.items():
  if i==j:continue
  x=a[i:j+1];ts=x['t'];P=x['P'];D=x['D'];Z=x['Z'];Y=x['Y'];pd=x['Pdot'];dd=x['Ddot']
  q=x['Y']/Z;f=pd/P;d=dd/D
  logP=float(np.log(P[-1]/P[0]));logD=float(np.log(D[-1]/D[0]));logZ=float(np.log(Z[-1]/Z[0]))
  ell=float(np.log(P[0]/D[0]));loss=logD-logP
  r=dict(t=[float(ts[0]),float(ts[-1])],Z=[float(Z[0]),float(Z[-1])],Y=[float(Y[0]),float(Y[-1])],
         R=[float(P[0]/D[0]),float(P[-1]/D[-1])],log_margin_start=ell,log_margin_end=ell-loss,
         log_loss=loss,logP=logP,logD=logD,logZ=logZ,logK=logD-logZ,log_alpha=logP-logZ,
         log_relative_loss_rate=split(d-f,ts),logP_rate=split(f,ts),logD_rate=split(d,ts),
         logK_rate=split(d-q,ts),log_alpha_rate=split(f-q,ts),logZ_rate=split(q,ts),
         absolute_net_accel=split(pd-dd,ts),absolute_production_accel=split(pd,ts),absolute_cost_accel=split(dd,ts),
         quad_abs_Y_error=float(np.trapezoid(pd-dd,ts)-(Y[-1]-Y[0])),
         quad_rel_margin_error=float(np.trapezoid(d-f,ts)-loss),
         geometry_cost_share=float((logD-logZ)/logD) if logD!=0 else None)
  if 'Pdot_pressure' in a.dtype.names:
   channels=dict(pressure=x['Pdot_pressure'],viscosity=x['Pdot_visc'],transport_cut=x['Pdot_conv_cut'])
   r['absolute_pressure_and_sources']={k:split(v,ts) for k,v in channels.items()}
   r['logP_pressure_and_sources']={k:split(v/P,ts) for k,v in channels.items()}
   r['max_native_split_error']=float(np.max(abs(pd-sum(channels.values()))))
   if 'Pdot_pressure_iso' in a.dtype.names:
    iso,dev=x['Pdot_pressure_iso'],x['Pdot_pressure_dev']
    r['pressure_internal_log']={'iso':split(iso/P,ts),'dev':split(dev/P,ts)}
    r['pressure_internal_absolute']={'iso':split(iso,ts),'dev':split(dev,ts)}
    r['pressure_internal_split_error']=float(np.max(abs(iso+dev-x['Pdot_pressure'])))
  out[name]=r
 return out
out={}
for d in sorted(p.glob('n*'))+sorted(p.glob('signed*')):
 if not d.is_dir() or not (d/'history.csv').is_file():continue
 data=(d/'history.csv').read_bytes();a=np.genfromtxt(d/'history.csv',delimiter=',',names=True)
 if a.ndim==0:continue
 assert np.all(a['P']>0) and np.all(a['D']>0)
 t=a['t'];q=a['Y']/a['Z'];ar=a['Pdot']/a['P']-q;kr=a['Ddot']/a['D']-q
 cross=lambda v:[list(map(float,t[i:i+2])) for i in np.flatnonzero((v[:-1]>0)&(v[1:]<=0))]
 out[d.name]={'history_sha256':hashlib.sha256(data).hexdigest(),'steps':len(a)-1,'windows':windows(a,True),'events':{'ratio_downcross':cross(ar-kr),'alpha_downcross':cross(ar),'K_downcross':cross(kr),'Ydot_downcross':cross(a['Ydot']),'Y_downcross':cross(a['Y']),'p_rms_derivative_downcross':cross(a['prms_dot']),'alpha_peak_t':float(t[np.argmax(a['P']/(2*a['Z']))]),'K_rate_min':float(kr.min())}}
 if d.name in ('signed80half','signed80split'):
  b=np.genfromtxt(p/'n80half'/'history.csv',delimiter=',',names=True)
  n=min(len(a),len(b));out[d.name]['replay_max_difference']={k:float(np.max(abs(a[k][:n]-b[k][:n]))) for k in b.dtype.names}
  out[d.name]['replay_lengths']=[len(a),len(b)]
 print(d.name, len(a), out[d.name]['windows']['crest_to_end']['log_loss'], out[d.name]['windows']['crest_to_end']['logK'],out[d.name]['windows']['crest_to_end']['log_alpha'])
(p/'cumulative.json').write_text(json.dumps(out,indent=2)+'\n')
