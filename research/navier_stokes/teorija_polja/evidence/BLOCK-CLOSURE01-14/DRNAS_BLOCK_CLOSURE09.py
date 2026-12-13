import json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).parent

def analyze(a, alpha=1.):
    t=np.array([r['t'] for r in a['records']]); F=np.array([r['F'] for r in a['records']]); Q=np.array([r['Q'] for r in a['records']]); nu=a['nu']; out=[]
    for j,K in enumerate(a['cuts'][1:],1):
        y=F[:,j]; p=int(np.argmax(y)); z=t[p]; tau=alpha/(nu*K*K); s=z-tau
        row=dict(K=K,peak_t=float(z),peak=float(y[p]),viscous_time=tau,full_window=bool(s>=0))
        if s>=0 and y[p]>0:
            fs=float(np.interp(s,t,y)); q0=np.array([np.interp(s,t,Q[:,l,j]) for l in range(5)]); dq=Q[p,:,j]-q0
            old=fs*np.exp(-2*alpha); required=y[p]-old
            # Independent lower bound using cumulative gross positive flux; no cohort attribution.
            row.update(start=float(s),initial=fs,old_upper_fraction=float(old/y[p]),new_lower_fraction=float(required/y[p]),gross_in=float(dq[2]),gross_out=float(dq[3]),diss=float(nu*dq[1]),required_new=float(required),gross_ratio=float(dq[2]/y[p]),margin=float(dq[2]-required),balance_error=float(y[p]-fs-dq[0]+nu*dq[1]))
            # Effective survival estimated via midpoint loss rate on sampled intervals.
            tt=np.r_[s,t[(t>s)&(t<z)],z]; ff=np.interp(tt,t,y); loss=np.interp(tt,t,Q[:,3,j]+nu*Q[:,1,j]); src=np.interp(tt,t,Q[:,2,j]); denom=(ff[:-1]+ff[1:])/2
            lam_dt=np.diff(loss)/np.maximum(denom,1e-300); decay=np.exp(-lam_dt); coeff=np.ones_like(lam_dt); np.divide(-np.expm1(-lam_dt),lam_dt,out=coeff,where=lam_dt!=0)
            mem=fs; new=0.
            for d,c,i in zip(decay,coeff,np.diff(src)):
                mem*=d;new=new*d+i*c
            row.update(old_est_fraction=float(mem/y[p]),new_est_fraction=float(new/y[p]),cohort_reconstruction_error=float((mem+new-y[p])/y[p]))
        out.append(row)
    return dict(alpha=alpha,n=a['n'],nu=nu,preload=a['preload'],T=a['T'],dt=a['dt'],energy_initial=a['F0'][0],energy_final=a['Ffinal'][0],max_tail_time_balance_error=a['max_tail_time_balance_error'],max_shell_algebra_error=a['max_shell_algebra_error'],peaks=out)
if __name__=='__main__':
    import sys
    if '--rerun' in sys.argv:
        from DRNAS_BLOCK_CLOSURE06 import run
        a=run(24,.02,.04,T=8,preload=True)
        (ROOT/'DRNAS_BLOCK_CLOSURE09_raw.json').write_text(json.dumps(a))
    data=json.loads((ROOT/'DRNAS_BLOCK_CLOSURE06_results.json').read_text())
    for n in [7,8,9]:data.append(json.loads((ROOT/f'DRNAS_BLOCK_CLOSURE{n:02d}_raw.json').read_text()))
    result=[analyze(a,alpha) for alpha in [1.,.5] for a in data]
    (ROOT/'DRNAS_BLOCK_CLOSURE09_results.json').write_text(json.dumps(result,indent=2))
    for a in result:
        print(a['n'],a['nu'],a['preload'],a['max_tail_time_balance_error'])
        for p in a['peaks']:print(p)
