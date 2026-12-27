#!/usr/bin/env python3
"""Artifact-only pressure oscillator diagnostic, no inferred pressure derivatives."""
import argparse,json
import numpy as np
p=argparse.ArgumentParser();p.add_argument('source');p.add_argument('out');a=p.parse_args()
r=json.load(open(a.source));nu=.001
out={}
for N,d in r['grids'].items():
 rows=d['rows'];rr=[]
 for q in rows:
  c=q['Z']/q['U'];chi=q['chi'];xi=q['xi'];X=q['X'];B=q['B'];ph=q['p0']/(2*nu**2*c*c);y=q['pw']/(2*nu**2*c*c*B);z=ph+y;Yp=B*y;V=B*X
  E=(Yp*Yp+max(ph,0)*V*V)/2
  Estar=(q['I']/2+2*q['Db'])/(c*B)
  Bs=q['Bprime']/q['sprime'];Vs=B*q['X_s']+Bs*X
  RX=q['Kprime']/(2*nu**2*c*c*B)-y
  vals=dict(p_hat=ph,y=y,z=z,minus_X_z=-X*z,Yp=Yp,V=V,E=E,Estar=Estar,Vs=Vs,V_pressure=Yp,V_nonpressure=B*RX,V_linear=-(1+chi)*V,V_identity_error=Vs-Yp-B*RX+(1+chi)*V,
   xi_z=xi*z,xi_ph=xi*ph,xi_y=xi*y,quadratic=-xi*X*X,xi_phX=xi*ph*X,xi_phEstar=xi*ph*Estar,xi_X2=xi*X*X,xi_ph2=xi*ph*ph,xi_y_endpoint=xi*y)
  rr.append(dict(t=q['t'],sprime=q['sprime'],**vals))
 tt=np.array([q['t'] for q in rr]);dt=np.diff(tt);sp=np.array([q['sprime'] for q in rr])
 def summary(v):
  v=np.array(v);f=v*sp;tr=lambda x:dt*(x[:-1]+x[1:])/2;iv=tr(f)
  return dict(initial=float(v[0]),last=float(v[-1]),minmax=[float(np.min(v)),float(np.max(v))],signed=float(np.sum(iv)),positive=float(np.sum(tr(np.maximum(f,0.)))),negative=float(np.sum(tr(np.minimum(f,0.)))),increasing_cells=int(np.sum(np.diff(v)>0)),decreasing_cells=int(np.sum(np.diff(v)<0)),signed_per_cell=iv.tolist())
 z={key:summary([q[key] for q in rr]) for key in rr[0] if key not in ('t','sprime')}
 z['pressure_derivatives']='UNAVAILABLE: actual p0_t and pw_t not stored; no secant treated as full NS derivative.'
 z['response_Cauchy_product']=z['xi_X2']['signed']*z['xi_ph2']['signed'];z['signed_demand_sq']=z['xi_phX']['signed']**2
 out[N]=dict(rows=rr,summary=z)
 print('P4_PRESSURE_ARTIFACT_SUMMARY',N,json.dumps({k:{kk:vv for kk,vv in v.items() if kk!='signed_per_cell'} if isinstance(v,dict) else v for k,v in z.items()}),flush=True)
json.dump(dict(scope='Artifact-only derived pressure oscillator quantities from existing numerical original P4 center 101 endpoints. No pressure jerk derivative measured. No continuum TV, no causal or longer-time conclusion.',input_coeff_hashes=r['coeff_hashes'],input_checkpoint_payload=r['checkpoint_payload'],grids=out),open(a.out,'w'),sort_keys=True)
