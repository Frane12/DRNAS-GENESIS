#!/usr/bin/env python3
"""Read-only same-history raw common recoil audit on existing matched snapshots."""
import json,sys,math,hashlib
from pathlib import Path
import numpy as np
from CORE_same_seed_refined_signed_physical_history import physical
root=Path(sys.argv[1]);out=sys.argv[2];stride=float(sys.argv[3])
r=json.load(open(root/'report.json'));N=r['N'];nu=r['nu'];K=r['K'];T=r['T'];rows=[]
for j,row in enumerate(r['rows']):
 t=row['t']
 if abs(t/stride-round(t/stride))>1e-10 and abs(t-T)>1e-12:continue
 f=root/'fields'/row['field_file']
 with open(f,'rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==row['field_sha']
 with np.load(f) as q:u=q['uh']
 d=physical(u,N,K,t,nu);d['field_sha']=row['field_sha'];rows.append(d)
 print('RAW_RECOIL_ACTUAL',N,t,d['p'],d['x'],d['Qgeom'],d['Rgeom'],d['z_e'],d['geom_viscous'],d['geom_net'],d['geom_identity_error'],flush=True)
ts=np.array([r['t'] for r in rows]);dt=np.diff(ts)
def summ(k):
 a=np.array([r[k] for r in rows]);trap=lambda b:float(np.sum(dt*(b[:-1]+b[1:])/2))
 return dict(initial=float(a[0]),last=float(a[-1]),minimum=float(np.min(a)),maximum=float(np.max(a)),signed=trap(a),positive=trap(np.maximum(a,0.)),negative=trap(np.minimum(a,0.)))
keys=('p','x','p_plus_x','pprime','xprime','Be','Beprime','Qgeom','Qmin','Rgeom','Rgeom_weighted','Rgeom_covariance','z_e','z_eprime','J_e','RK_viscous','Vp_nu','viscous_mean_return','geom_viscous','geom_net','geom_direct','geom_identity_error','Beprime_error','P_positive','P_negative','pressure_in_positive_stretch','pressure_in_negative_stretch','K','Kprime','P','Pprime')
res={k:summ(k) for k in keys};ep=rows[-1]['p_plus_x']-rows[0]['p_plus_x']
events={}
for k in ('geom_net','pprime','xprime','z_e','z_eprime','J_e','Kprime','Pprime'):
 events[k]=[(a['t'],b['t'],a[k],b[k]) for a,b in zip(rows,rows[1:]) if a[k]*b[k]<0]
report=dict(scope='Same actual accepted native periodic full fields, no dynamics replay and no new cutoff. Full raw common Euler/NS physical-time recoil identities from direct NS tangent. Trapezoidal signed integral not interval-certified; quadrature gap retained. No viscosity division or new reserve.',N=N,nu=nu,T=T,field_sha=r['field_sha'],sample_stride=stride,rows=rows,integrals=res,endpoint_change=ep,quadrature_error=ep-res['geom_net']['signed'],events=events)
json.dump(report,open(out,'w'),sort_keys=True)
print('RAW_RECOIL_ACTUAL_SUMMARY',json.dumps({k:v for k,v in report.items() if k!='rows'}),flush=True)
