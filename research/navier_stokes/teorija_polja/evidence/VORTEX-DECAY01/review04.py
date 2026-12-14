"""Audit vortex-core dynamics. Uses all samples, never extrapolates past end."""
import json,sys,math,hashlib
import numpy as np
from pathlib import Path
def records(d,h):
    t=np.array([v['t'] for v in d['rows']])
    def col(k):return np.array([v['core'][str(h)][k] for v in d['rows']])
    return (t,*(col(k) for k in ('Z','P','D','R','f')))
def window(d,h,a,b):
    t,z,p,diss,r,f=records(d,h)
    idx=(t>=a-1e-10)&(t<=b+1e-10)
    t,z,p,diss,r,f=[y[idx] for y in (t,z,p,diss,r,f)]
    assert abs(t[0]-a)+abs(t[-1]-b)<1e-12
    def integ(v):return float(np.trapezoid(v,t))
    out=dict(a=a,b=b,Z0=float(z[0]),Z1=float(z[-1]),P=integ(p),D=integ(diss),R=integ(r),absR=integ(abs(r)),
             change=float(z[-1]-z[0]),budget_error=float(z[-1]-z[0])-integ(p-diss+r),
             J_min=float(p.min()),J_max=float(p.max()),surplus=integ(np.maximum(p-diss,0.)))
    if np.min(z)>1e-6 and np.min(diss)>0:
        loss=integ(diss/z)
        supply=integ(p/z)
        residual=integ(r/z)
        obs=float(np.log(z[0]/z[-1]))
        out.update(drop=1-float(z[-1]/z[0]),weighted_loss=loss,weighted_supply=supply,
          log_deficit=loss-supply,log_R=residual,log_R_abs=integ(abs(r)/z),log_drop=obs,
          log_quadrature_error=obs-(loss-supply-residual),p_over_d_max=float(np.max(p/diss)),
          radius_max=float(np.max(np.sqrt(2*d['nu']*z/diss))))
    return out
def one(path):
    d=json.loads(path.read_text())
    out={k:v for k,v in d.items() if k!='rows'}
    out['filename']=path.name
    out['sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    out['levels']={}
    for h in (0,8,12,16,20,24):
        t,z,p,diss,r,f=records(d,h)
        assert np.all(np.diff(t)>0) and np.all(z>=0) and np.all((f>=0)&(f<=1))
        assert np.allclose(t,np.arange(len(t))*d['stride']*d['dt'],atol=1e-14)
        i=int(z.argmax())
        half=None
        cross=np.flatnonzero(z[i:]<=z[i]/2)
        if z[i]>1e-6 and len(cross):
            j=i+cross[0]
            half=float(t[j-1]+(t[j]-t[j-1])*(z[j-1]-z[i]/2)/(z[j-1]-z[j]))
        active=np.flatnonzero(z>0)
        end=float(t[active[-1]+1]) if len(active) and active[-1]+1<len(t) else None
        parts=[v['core'][str(h)] for v in d['rows'] if 'mag' in v['core'][str(h)]]
        grad_err=max(abs(u['mag']+u['direction']-u['D']) for u in parts)
        out['levels'][str(h)]=dict(peak_t=float(t[i]) if z[i]>0 else None,peak=float(z[i]),half_t=half,
            first_zero_after_last_active=end,max_abs_diss_grad_gap=grad_err,
            early=window(d,h,.30,.60))
        if h==0:assert abs(r).max()<1e-8 and grad_err<1e-8
    rr=d['rows']
    out['energy_error']=float(rr[0]['E']-rr[-1]['E']-2*d['nu']*np.trapezoid(records(d,0)[1],t))
    if d['end']>=1.2:
        out['levels']['12']['late']=window(d,12,.60,1.20)
    return out
def compare(d1,d2):
    a,b=[json.loads(Path(i).read_text()) for i in [d1,d2]]
    times=lambda d:{round(r['t'],8):r['core']['12'] for r in d['rows']}
    A,B=times(a),times(b)
    common=sorted(set(A)&set(B))
    return {'files':[str(d1),str(d2)],'h':12,'end':common[-1],'n':len(common),
       'max_abs':{k:max(abs(A[t][k]-B[t][k]) for t in common) for k in ['Z','P','D','R','f']}}
if __name__=='__main__':
    paths=[Path(p) for p in sorted(sys.argv[1:])]
    result=[one(p) for p in paths]
    comparisons=[compare(a,b) for i,a in enumerate(paths) for b in paths[i+1:] if 'original' in str(a) and 'original' in str(b)]
    Path('review04.json').write_text(json.dumps({'cases':result,'comparisons':comparisons},indent=2,allow_nan=False)+'\n')
    for s in result:print(s['filename'],s['levels']['12'])
