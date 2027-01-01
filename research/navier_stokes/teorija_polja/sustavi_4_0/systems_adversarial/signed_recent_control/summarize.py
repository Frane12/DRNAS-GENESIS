import json,sys,numpy as np
from scipy.integrate import trapezoid
def unique_record(rows,j):return sorted({r['t']:r for r in rows if r['record']==j}.values(),key=lambda x:x['t'])
def reduce(fn):
    d=json.load(open(fn));out={k:d.get(k) for k in ['N','Q','K','Kp','dt','T','sample','nu','split_only','h_only','real_records']};out['file']=fn;out['jumps']=d['jumps'];out['records']=[]
    for j in range(d['real_records']+1):
        rr=unique_record(d['rows'],j);ts=[x['t'] for x in rr];ds=[x['diagnostic'] for x in rr];ns=[x['natural'] for x in rr]
        def mx(k):return max(x[k] for x in ds if k in x)
        def i(k):return float(trapezoid([x[k] for x in ds],x=ts)) if len(ts)>1 else 0
        outrec=dict(j=j,start=ts[0],end=ts[-1],endZ=rr[-1]['Z'],X_integral=float(trapezoid([a['record_X_integrand'] for a in rr],x=ts)),h_start=ds[0]['hmax'],h_end=ds[-1]['hmax'],gamma_max=max(a['gamma_sample'] for a in rr),gamma_upper_max=max(a['gamma_upper'] for a in rr),ell_grid=rr[0]['ell_grid'],ball05_gamma_max=max(a['gamma_ball05'] for a in rr),G_closure_max=mx('G_closure'),Phi_closure_max=mx('Phi_closure'),spatial_G_closure_max=mx('spectral_G_closure'),spatial_G_closure_integral=i('spectral_G_closure'),projection_sup=mx('projection_aligned_sup'),projection_sup_integral=i('projection_aligned_sup'),W_aligned=i('aligned_positive_sup'),W_aligned_phys=i('aligned_phys_positive_sup'),W_Gnorm=i('G_reaction_all_sup'),W_Gnorm_phys=i('G_reaction_sup'),W_Phinorm=i('Phi_reaction_all_sup'),natural_upper_ratios={k:max(x[k] for x in ns) for k in ns[0] if '_ratio_p' in k})
        outrec['natural_h_peak']=max(x['hmax'] for x in ns)
        outrec['natural_X3_peak']=outrec['X_integral']**3*outrec['natural_h_peak']
        outrec['exact_peak_lower_constant_K1']=(np.log(2)/(4*2**(13/6)))**3
        if not d.get('split_only'):
            outrec.update(h_response_max=mx('signed_h_response'),h_projection_max=mx('passive_projection_h'),h_passive_min=min(x['passive_h_min'] for x in ds))
            if 'signed_G_response' in ds[0]:outrec.update(G_response_max=mx('signed_G_response'),G_projection_max=mx('passive_projection_G'))
            age=[(t,x) for t,x in zip(ts,ds) if 'age_window' in x]
            if age:
                t,x=age[-1];outrec['age_end']={k:x[k] for k in ['age_window','old_h_positive','recent_h_positive','signed_h_response','age_closure','same_h_receiver','old_G','recent_G','signed_G_response','same_G_receiver'] if k in x};outrec['age_end']['t']=t
        if d.get('split_only'):
            sp=[x['split'] for x in ds];outrec['split_max']={k:max(x[k] for x in sp) for k in ['q_relative','H_relative','G_reconstruction_relative','Phi_reconstruction_relative']};outrec['split_end']={k:sp[-1][k] for k in sp[-1]}
        out['records'].append(outrec)
    return out
if __name__=='__main__':print(json.dumps([reduce(x) for x in sys.argv[1:]],indent=2))
