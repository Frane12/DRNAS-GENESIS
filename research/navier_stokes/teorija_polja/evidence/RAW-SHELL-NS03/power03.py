"""Signed flux and true viscous loss. Trapezoidal sampling, no enclosed quadrature."""
import sys,json
from pathlib import Path
import numpy as np

def measure(raw):
    out={k:raw[k] for k in ('case','n','dt','end','nu','steps','adv','E_end','summary')}
    flux=[]
    for k in (8,16,32):
        rows=raw['series'][str(min(k,16))]
        def col(key):return np.array([r[key] for r in rows])
        t=col('t')
        A,J,V,dA=map(col,('C','J_hi','visc_hi','dC') if k==32 else ('A','J','visc','dA'))
        assert max(abs(J-V-dA))<1e-10 and min(V)>=0.
        assert len(t)==out['steps']+1 and t[0]==0. and abs(t[-1]-out['end'])<1e-14
        i=int(A.argmax())
        def hit(fraction):
            q=np.flatnonzero(A>=A[i]*fraction)[-1]
            if q==len(A)-1:return None
            return float(t[q]+(t[q+1]-t[q])*(A[i]*fraction-A[q])/(A[q+1]-A[q]))
        def integral(a,start=0):return float(np.trapezoid(a[start:],t[start:]))
        def account(start):
            return dict(J=integral(J,start),visc=integral(V,start),
                        forward=integral(np.maximum(0,J),start),reverse=integral(np.maximum(0,-J),start),
                        min_J=float(min(J[start:])),max_J=float(max(J[start:])),
                        dA=float(A[-1]-A[start]),defect=float(A[-1]-A[start]-integral(dA,start)))
        flux.append(dict(K=k,t_peak=float(t[i]),A_peak=float(A[i]),A_end=float(A[-1]),t_half=hit(.5),
                         t_tenth=hit(.1),all=account(0),from_peak=account(i)))
    out['flux']=flux
    if 'directions' in raw:
        ds=raw['directions']
        t=np.array([v['t'] for v in ds])
        d=np.array([v['diss'] for v in ds])
        diss=float(np.trapezoid(d,t))
        out['direction_samples']=len(ds)
        out['trapezoid_loss']=diss
        out['loss_error']=diss-(raw['series']['8'][0]['E']-raw['E_end'])
        for key in ('velocity','vorticity'):
            along=np.array([v[key]['along'] for v in ds])
            out[key]=dict(weighted=float(np.trapezoid(d*along,t)/diss),minimum=float(along.min()),
                          maximum=float(along.max()),max_undefined=max(x[key]['undefined'] for x in ds))
    return out

if __name__=='__main__':
    out=measure(json.loads(Path(sys.argv[1]).read_text()))
    Path('power.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('POWER03',json.dumps(out['flux']))
