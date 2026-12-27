#!/usr/bin/env python3
"""Artifact-only repair of sampled M^2 drift bookkeeping.
RK4 multiple same-t approximants are not an AC running record; do not identify their
boolean active indicator with M'_continuum. Use actual discrete Stieltjes increments,
retain original failed diagnostics and no reconstructed D_lambda (force modes absent)."""
import argparse,json,math
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('out');a=p.parse_args()
r=json.load(open(a.input));rows=r['rows'];assert len(rows)==4*r['nsteps']
assert all(rows[i]['source']['Mz']<=rows[i+1]['source']['Mz']+1e-14 for i in range(len(rows)-1))
# Retain exact monotone accumulated sampled weights at each stage. The dot-state is a
# discrete reverse-stage cotangent, so this is a convergent numerical test, not exact energy.
drift=0.;driftstep=0.
for x,y in zip(rows,rows[1:]):
 dw=y['source']['Mz']**2-x['source']['Mz']**2
 drift+=.25*dw*(x['phi2']+y['phi2'])
for i in range(0,len(rows),4):
 x=rows[i];y=rows[i+4] if i+4<len(rows) else rows[-1]
 yphi=y['phi2'] if i+4<len(rows) else 0.
 driftstep+=.25*(y['source']['Mz']**2-x['source']['Mz']**2)*(x['phi2']+yphi)
m=r['weighted']['M'];nu=.0002;lhs=lambda d:m['endpoint']+nu*m['gradient']+d;res=lambda d:abs(lhs(d)-m['forcing'])/max(1e-15,abs(lhs(d)),abs(m['forcing']))
z=r['weighted']['Z']
out=dict(scope='Artifact-only actual discrete Stieltjes sampled M² increments, not continuous record derivative; original flawed stage-boolean Mprime retained; Dlambda correction unavailable without stored modal f. Z² actual signed derivative unchanged.',N=r['N'],dt=r['dt'],sampled_M_drift_original=m['drift'],sampled_M_drift_stieltjes=drift,sampled_M_drift_step=driftstep,sampled_M_energy_relative_original=m['energy_relative_residual'],sampled_M_energy_relative_stieltjes=res(drift),sampled_M_energy_relative_step=res(driftstep),Z_energy_relative=z['energy_relative_residual'],min_actual_stage_Zprime=min(x['source']['Zprime'] for x in rows),max_actual_stage_Zprime=max(x['source']['Zprime'] for x in rows),Dlambda_corrected=None,source_direct=r['source_direct'],boundary=r['boundary'],actual_qPhi=r['actual_qPhi'],adjoint_dual_relative=r['dual_relative_error'],sampled_M_drift_minus_Z=drift-z['drift'])
json.dump(out,open(a.out,'w'),sort_keys=True);print('C12_SAMPLED_ADJOINT_STIELTJES',json.dumps(out),flush=True)
