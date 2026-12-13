import json
from pathlib import Path
import numpy as np
from DRNAS_BLOCK_CLOSURE06 import run
from DRNAS_BLOCK_CLOSURE07 import analyze
ROOT=Path(__file__).parent

def inspect(a):
    t=np.array([r['t'] for r in a['records']]); F=np.array([r['F'] for r in a['records']]); Q=np.array([r['Q'] for r in a['records']]); K=np.array(a['cuts']); nu=a['nu']; e=np.column_stack((F[:,:-1]-F[:,1:],F[:,-1]))
    def interp(x,arr):
        j=np.clip(np.searchsorted(t,x)-1,0,len(t)-2); w=(x-t[j])/(t[j+1]-t[j]); return (1-w)*arr[j]+w*arr[j+1]
    def window(s,z,j):
        dq=interp(z,Q)-interp(s,Q); de=interp(z,e)-interp(s,e); diff=dq[:,j]-dq[:,j+1];
        return dict(start=s,end=z,donor_initial=float(interp(s,e)[j]),donor_final=float(interp(z,e)[j]),donor_change=float(de[j]),upstream_net=float(dq[0,j]),downstream_net=float(dq[0,j+1]),downstream_forward=float(dq[2,j+1]),downstream_backward=float(dq[3,j+1]),donor_diss=float(nu*diff[1]),downstream_storage_change=float((interp(z,F)-interp(s,F))[j+1]),downstream_diss=float(nu*dq[1,j+1]),donor_balance=float(de[j]-diff[0]+nu*diff[1]),tail_balance=float((interp(z,F)-interp(s,F))[j+1]-dq[0,j+1]+nu*dq[1,j+1]))
    cs=analyze(a)['cycles']; pairs=[]
    for i,(p,c) in enumerate(zip(cs,cs[1:]),1):
        s,z=p['peak_t'],c['peak_t']; d=dict(K=int(K[i]),next_K=int(K[i+1]),peak_lag=z-s,scaled_peak_lag=float(nu*K[i+1]**2*(z-s)),overlap=max(0.,min(p['end'],c['end'])-max(p['start'],c['start'])),donor_lifetime=p['lifetime'],receiver_lifetime=c['lifetime'],donor_censored=p['censored'],receiver_censored=c['censored'],receiver_peak_after_donor_end=bool(z>p['end']))
        if z>s: d['peak_window']=window(s,z,i)
        if c['end']>p['end']: d['after_donor_cycle']=window(max(p['end'],c['start']),c['end'],i)
        pairs.append(d)
    return dict(n=a['n'],nu=nu,dt=a['dt'],preload=a['preload'],T=a['T'],cycles=cs,pairs=pairs,energy_initial=a['F0'][0],energy_final=a['Ffinal'][0],time_residual=a['max_tail_time_balance_error'])
if __name__=='__main__':
    data=json.loads((ROOT/'DRNAS_BLOCK_CLOSURE06_results.json').read_text()); data.append(json.loads((ROOT/'DRNAS_BLOCK_CLOSURE07_raw.json').read_text()))
    raw=run(24,.03,.04,T=12,preload=True)
    (ROOT/'DRNAS_BLOCK_CLOSURE08_raw.json').write_text(json.dumps(raw)); data.append(raw)
    result=[inspect(a) for a in data]; (ROOT/'DRNAS_BLOCK_CLOSURE08_results.json').write_text(json.dumps(result,indent=2)); print(json.dumps(result,indent=2))
