"""Diagnose response timing using already sampled VISCOUS-RESPONSE12 data."""
import argparse,csv,json,math
from pathlib import Path
from viscous_response12 import integrate

def interp(rows,t):
    if t<=rows[0]['t']: return dict(rows[0])
    if t>=rows[-1]['t']: return dict(rows[-1])
    for a,b in zip(rows,rows[1:]):
        if a['t']<=t<=b['t']:
            if t==a['t']: return dict(a)
            if t==b['t']: return dict(b)
            f=(t-a['t'])/(b['t']-a['t'])
            c={k:(1-f)*a[k]+f*b[k] for k in a.keys()&b.keys()
               if isinstance(a[k],(float,int)) and isinstance(b[k],(float,int))}
            c['t']=t;return c
    raise AssertionError('Time outside sampled interval')

def interval(rows,l,r):
    assert l<=r
    pts=[interp(rows,l)]
    pts.extend(a for a in rows if l<a['t']<r)
    if r>l:pts.append(interp(rows,r))
    return pts

def integral(pts,key):
    return math.fsum((b['t']-a['t'])*(a[key]+b[key])/2 for a,b in zip(pts,pts[1:]))

def square_dose(rows, channel, positive):
    total=[]
    for a,b in zip(rows,rows[1:]):
        q0,q1=channel(a),channel(b);h=b['t']-a['t']
        u,v=0.,1.
        if positive:
            if max(q0,q1)<=0: continue
            if q0<0: u=-q0/(q1-q0)
            if q1<0: v=-q0/(q1-q0)
        def val(s):
            q=q0+s*(q1-q0);Z=a['Z']+s*(b['Z']-a['Z'])
            return q*q*Z
        total.append(h*(v-u)*(val(u)+4*val((u+v)/2)+val(v))/6)
    return math.fsum(total)

def report(rows):
    budgets=integrate(rows);allout={}
    for R in (.25,.5):
        ar=[p for p in rows if p['R']==R]
        items=[];events=budgets[str(R)]['episodes']
        for idx,e in enumerate(events):
            pts=interval(ar,e['t0'],e['t1']);bpeak=max(pts,key=lambda x:x['Bnear'])
            onset,end=pts[0],pts[-1];scale=bpeak['Bnear']/(2*bpeak['Z'])
            rec=dict(index=idx,active_interval=e,near_stretch_peak_time=bpeak['t'],near_stretch_peak=bpeak['Bnear'],
              peak_enstrophy_weighted_near_rate=scale,near_stock_at_onset=onset['D'],near_stock_at_end=end['D'],
              D_at_near_peak=bpeak['D'],peak_to_closure_time=None if e['right_censored'] else e['t1']-bpeak['t'],
              dimensionless_peak_to_closure=None if e['right_censored'] else scale*(e['t1']-bpeak['t']),
              frozen_tangent_minus_projected_dose=e['signed_full_frozen']-e['signed_projected'])
            keys=['D_magnitude','D_direction','D_unresolved']
            if all(all(k in p for k in keys) for p in pts):
                rec['gradient_stock_change']={k:end[k]-onset[k] for k in keys}
                rec['signed_gradient_response']={mode:{k:integral(pts,f'Dprime_{mode}_{k}') for k in ('magnitude','direction','unresolved','total')} for mode in ('nonlinear_full','nonlinear_projected','viscous')}
                peak=max(pts,key=lambda x:x['Dprime_nonlinear_full_total'])
                rec['peak_full_nonlinear_gradient_rate']=peak['Dprime_nonlinear_full_total']
                rec['peak_full_nonlinear_gradient_time']=peak['t']
                rec['gradient_peak_minus_stretch_peak_time']=peak['t']-bpeak['t']
                rec['gradient_peak_at_window_boundary']=peak['t'] in (e['t0'],e['t1'])
            bkeys=['Bnear_prime_full_pressure','Bnear_prime_full_viscous','Bnear_prime_full_deformation','Bnear_prime_full_filter_commutator','Dprime']
            if all(all(k in p for k in bkeys) for p in pts):
                parts={k:integral(pts,k) for k in bkeys}
                parts['minus_Dprime']=-parts.pop('Dprime')
                rec['signed_full_frozen_Hprime_parts']=parts
                rec['signed_full_frozen_Hprime_sum']=sum(parts.values())
                # Sampled integral of each active term in U_n dτ=H_n'/Z² dt.
                doses={}
                for k in bkeys:
                    tmp=[dict(t=p['t'],normalized=p[k]/p['Z']**2) for p in pts]
                    doses[k]=integral(tmp,'normalized')
                doses['minus_Dprime']=-doses.pop('Dprime')
                rec['signed_full_frozen_active_normalized_parts']=doses
                # Recovery is already a part of minus_Dprime; do not sum again.
                rec['viscous_recovery_already_in_minus_Dprime']=integral(pts,'Dprime_viscous_recovery')
            corekeys=['core_Bnear','core_Bfar','core_D','chi_t','chi_transport','chi_diffusion','core_projection','core_quadrature_residual']
            if all(all(k in p for k in corekeys) for p in pts):
                rec['signed_core_terms']={k:integral(pts,k) for k in corekeys}
            if not e['right_censored']:
                stop=events[idx+1]['t0'] if idx+1<len(events) else ar[-1]['t']
                after=interval(ar,e['t1'],stop);p=max(after,key=lambda x:x['D'])
                rec['post_closure_dissipation_peak']=p['D'];rec['post_closure_dissipation_peak_time']=p['t']
                rec['post_closure_window_ends_at_recorded_time']=idx+1==len(events)
                rec['post_closure_dissipation_peak_at_window_boundary']=p['t'] in (e['t1'],stop)
            items.append(rec)
        full=square_dose(ar,lambda p:p['Q']+p['Qfar'],True)
        near=square_dose(ar,lambda p:p['Q'],True)
        far=square_dose(ar,lambda p:p['Qfar'],False)
        assert abs(near-budgets[str(R)]['Jnear'])<1e-10*(1+near)
        assert math.sqrt(full)<=math.sqrt(near)+math.sqrt(far)+1e-10
        allout[str(R)]=dict(episodes=items,sampled_J_full=full,sampled_J_near=near,sampled_J_far=far)
    return dict(scope='SAMPLED RESPONSE TIMING; NO CAUSAL OR CONTINUUM CERTIFICATE',
        method='Each positive global Hnear interval, fixed R, no fitted constants; timing and signed response are same-trajectory diagnostics; frozen full tangent is not actual Galerkin evolution.',radii=allout)

def selftest():
    rows=[dict(R=R,t=float(i),Z=1.,Q=q,Qfar=0.,g_projected=2/3,g_full_frozen=2/3,core_quadrature_residual=0.,Bnear=B,D=B-q)
          for i,(q,B) in enumerate([(0.,1.),(1.,3.),(0.,2.),(-1.,1.)]) for R in (.25,.5)]
    e=report(rows)['radii']['0.5']['episodes'][0]
    assert e['near_stretch_peak_time']==1 and e['peak_to_closure_time']==1
    assert e['dimensionless_peak_to_closure']==1.5 and e['post_closure_window_ends_at_recorded_time']
    print('PHYSICAL-BRAKE13 response-window/censoring selftest PASS')

def main():
    p=argparse.ArgumentParser();p.add_argument('--csv',type=Path);p.add_argument('--out',type=Path);a=p.parse_args();selftest()
    if a.csv is None:return
    if a.out is None:p.error('--out required with --csv')
    with a.csv.open() as f:
        rows=[{k:float(v) for k,v in row.items() if v!=''} for row in csv.DictReader(f)]
    a.out.write_text(json.dumps(report(rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
