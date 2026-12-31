#!/usr/bin/env python3
"""Signed pressure zone integrals, retaining all source/receiver signs and marker diffusion."""
import numpy as np, csv, json, hashlib, sys
from pathlib import Path
root=Path(__file__).parent
base=root.parent/'physics_singular_stress/adversarial'
if not base.exists():base=root.parent/'physics_singular_stress'
def integ(v,t):
 dt=np.diff(t);a=v[:-1];b=v[1:];net=np.trapezoid(v,t)
 both=(a>=0)&(b>=0);cross=(a*b<0)
 pos=np.sum(dt[both]*(a[both]+b[both])/2)
 if np.any(cross):
  ap=np.maximum(a[cross],b[cross]); neg=np.minimum(a[cross],b[cross]);pos+=np.sum(dt[cross]*ap*ap/(2*(ap-neg)))
 return dict(net=float(net),positive=float(pos),negative=float(net-pos))
cols=['iso_core','iso_out','dev_core','dev_out','dev_total','core_pos_to_core','core_pos_to_out','core_neg_to_core','core_neg_to_out','out_pos_to_core','out_pos_to_out','out_neg_to_core','out_neg_to_out','res_to_core','res_to_out']
data={}
for folder in [root/'n80',root/'n80half']:
 p=folder/'zones.csv'
 if not p.exists():continue
 raw=p.read_bytes()
 lines=raw.decode().splitlines();head=lines[0].split(',')
 # Only complete rows (during progress read).
 groups={}
 for r in csv.DictReader(lines):
  if None in r or any(v is None or v=='' for v in r.values()):continue
  name=r['mask'];groups.setdefault(name,[]).append({k:float(v) for k,v in r.items() if k!='mask'})
 # include rows only when all three masks logged
 n=min(map(len,groups.values()))
 if n<2 or len(groups)!=3:continue
 a={name:{k:np.array([r[k] for r in group[:n]]) for k in group[0]} for name,group in groups.items()}
 dyn=a['dynamic'];t=dyn['t'];P=dyn['P'];R=P/dyn['D']
 jj=int(np.argmax(R));i=int(np.argmin(dyn['Ydot']));hits=np.flatnonzero(dyn['Z']>=2000)
 windows={'start_to_end':(0,n-1),'crest_to_end':(jj,n-1)}
 if len(hits):
  j=int(hits[0]);windows['crest_to_first_record']=(jj,j)
  if i<j:windows['Ydot_min_to_first_record']=(i,j)
 if i<n-1:windows['Ydot_min_to_end']=(i,n-1)
 result={'rows':n,'sha256':hashlib.sha256(raw).hexdigest(),'t_end':float(t[-1]),'crest_index':jj,'Ydot_min_index':i,'first_record_index':int(hits[0]) if len(hits) else None,'masks':{}}
 for name,b in a.items():
  g={}
  g['state_start']={k:float(b[k][0]) for k in b if k not in ('step',)}
  g['state_end']={k:float(b[k][-1]) for k in b if k not in ('step',)}
  if len(hits):g['state_first_record']={k:float(b[k][hits[0]]) for k in b if k not in ('step',)}
  g['max_matrix_error']=float(max(abs(b['matrix_error_core']).max(),abs(b['matrix_error_out']).max()))
  g['max_q_res_rms']=float(b['q_res_rms'].max())
  g['max_volume_change']=float(max(abs(b['volume']-b['volume'][0])))
  g['min_marker']=float(min(b['marker_min']));g['max_marker']=float(max(b['marker_max']))
  g['max_face_CFL']=float(max(b['max_face_CFL']));g['max_face_div']=float(max(b['max_face_div']))
  g['min_Z_share']=float(min(b['Z_share']));g['max_Z_share']=float(max(b['Z_share']))
  g['events']={k:[{'bracket':[float(t[i]),float(t[i+1])],'direction':'down' if b[k][i]>0 else 'up'} for i in np.flatnonzero((b[k][:-1]>0)!=(b[k][1:]>0))] for k in ['dev_out','dev_core','core_neg_to_out','out_pos_to_core','out_pos_to_out','out_neg_to_out']}

  g['windows']={}
  for key,(l,h) in windows.items():
   if l==h:continue
   ss=slice(l,h+1);pressure=b['iso_core']+b['iso_out']+b['dev_total']
   q={k:integ(b[k][ss]/P[ss],t[ss]) for k in cols}
   absq={k:integ(b[k][ss],t[ss]) for k in cols}
   g['windows'][key]={'t':[float(t[l]),float(t[h])],'log_work':q,'absolute_work':absq,
      'total_pressure_log':integ(pressure[ss]/P[ss],t[ss]),
      'dev_C_plus_O_error':q['dev_core']['net']+q['dev_out']['net']-q['dev_total']['net'],
      'marker_overlap_start':float(b['overlap_dynamic'][l]),'marker_overlap_end':float(b['overlap_dynamic'][h])}
  result['masks'][name]=g
 # verify matching original trajectory
 prior=base/('n80half' if folder.name=='n80half' else 'n80')/'history.csv'
 r=np.genfromtxt(prior,delimiter=',',names=True);m=min(len(r),len(t))
 match=abs(r['t'][:m]-t[:m])<=1e-14
 result['old_scalar_matching_rows']=int(match.sum())
 result['old_scalar_diffs']={k:float(max(abs(r[k][:m][match]-dyn[k][:m][match]))) for k in ['t','Z','P','D','Y','Ydot','tail']}
 if folder.name=='n80half':
  rr=np.genfromtxt(base/'signed80split'/'history.csv',delimiter=',',names=True);m=min(len(rr),len(t))
  result['pressure_replay_abs_error']=float(max(abs((dyn['iso_core']+dyn['iso_out']+dyn['dev_total'])[:m]-rr['Pdot_pressure'][:m])))
  result['iso_replay_abs_error']=float(max(abs((dyn['iso_core']+dyn['iso_out'])[:m]-rr['Pdot_pressure_iso'][:m])))
  result['dev_replay_abs_error']=float(max(abs(dyn['dev_total'][:m]-rr['Pdot_pressure_dev'][:m])))
 data[folder.name]=result
 print(folder.name,'n',n,'t',t[-1],'Z',dyn['Z'][-1],'first',result['first_record_index'])
 for k,g in result['masks'].items():
  z=g['windows'].get('crest_to_first_record',g['windows'].get('crest_to_end',{}));a=z.get('log_work',{})
  print(k,'volume',g['state_end']['volume'],'Z share',g['state_end']['Z_share'],'mix',g['state_end']['marker_mixing'],'range',g['min_marker'],g['max_marker'],'dev core/out',a.get('dev_core',{}).get('net'),a.get('dev_out',{}).get('net'))
(root/'results.json').write_text(json.dumps(data,indent=2)+'\n')
