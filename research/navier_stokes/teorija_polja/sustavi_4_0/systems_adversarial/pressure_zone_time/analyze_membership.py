#!/usr/bin/env python3
"""Actual native density on four disjoint weighted membership groups."""
import numpy as np,csv,json,hashlib
from pathlib import Path
root=Path(__file__).parent
p=root/'membership80half'/'membership.csv'
raw=p.read_bytes();groups={}
for r in csv.DictReader(raw.decode().splitlines()):
 if None in r or any(v is None or v=='' for v in r.values()):continue
 groups.setdefault(r['label'],{}).setdefault(r['group'],[]).append({k:float(v) for k,v in r.items() if k not in ('label','group')})
n=min(len(a) for g in groups.values() for a in g.values())
res={'rows':n,'sha256':hashlib.sha256(raw).hexdigest(),'labels':{}}
for key,g in groups.items():
 d={nm:{k:np.array([r[k] for r in a[:n]]) for k in a[0]} for nm,a in g.items()}
 a=d['both'];t=a['t'];P=a['P'];R=P/a['D'];i=int(np.argmax(R));hits=np.flatnonzero(a['Z']>=2000)
 points={'start':0,'end':n-1,'crest':i,'min_Ydot':int(np.argmin(a['Ydot']))}
 if len(hits):points['first_record']=int(hits[0])
 out={'sample':{name:{'t':float(t[j]),**{k:{col:float(v[col][j]) for col in ['volume','Z_share','iso','dev','pressure']} for k,v in d.items()}} for name,j in points.items()},'windows':{}}
 for name,lo,hi in [('crest_to_end',i,n-1),('crest_to_first_record',i,int(hits[0]) if len(hits) else i),('min_Ydot_to_end',points['min_Ydot'],n-1)]:
  if lo>=hi:continue
  out['windows'][name]={g:{c:float(np.trapezoid(v[c][lo:hi+1]/P[lo:hi+1],t[lo:hi+1])) for c in ['iso','dev','pressure']} for g,v in d.items()}
 out['max_partition_volume_error']=float(max(abs(sum(v['volume'] for v in d.values())-1)))
 out['max_partition_Z_error']=float(max(abs(sum(v['Z_share'] for v in d.values())-1)))
 # verify direct against independent native matrix file
 zf=root/'n80half'/'zones.csv';z=list(csv.DictReader(zf.open()));zz=[r for r in z if r['mask']==key];dy=[r for r in z if r['mask']=='dynamic'];m=min(n,len(zz),len(dy))
 if m:
  k=lambda name:np.array([float(r[name]) for r in zz[:m]])
  l=lambda name:np.array([float(r[name]) for r in dy[:m]])
  out['matrix_direct_error']={c:float(max(abs(d['both'][c][:m]+d['material_only'][c][:m]-k(c+'_core')))) for c in ['iso','dev']}
  out['dynamic_direct_error']={c:float(max(abs(d['both'][c][:m]+d['dynamic_only'][c][:m]-l(c+'_core')))) for c in ['iso','dev']}
 res['labels'][key]=out
 print(key,'end',out['sample']['end'],'first',out['sample'].get('first_record'))
(root/'membership_results.json').write_text(json.dumps(res,indent=2)+'\n')
