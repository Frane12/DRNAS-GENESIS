"""Aggregate threshold, time, spatial, parameter and balance checks. No continuum certification."""
import json,math
from pathlib import Path
import numpy as np
from volume03 import Grid
from lattice02 import B
def get(path):return json.loads(Path(path).read_text())
def take(rows,key):return np.array([v[key] for v in rows])
def span(t,a,b):return (t>=a-1e-10)&(t<=b+1e-10)
def integ(t,y):return float(np.trapezoid(y,t))
def exposure(t,x,split=.5,end=.8):
    result=[]
    for a,b in [(0.,split),(split,end)]:
        m=span(t,a,b);f=x[m];T=t[m];active=T[f>0];peak=float(f.max())
        obs=integ(T,f)
        result.append(dict(peak=peak,peak_time=float(T[np.argmax(f)]) if peak else None,
            area=obs,effective_time=obs/peak if peak else None,
            support=[float(active.min()),float(active.max())] if peak else None))
    return dict(blocks=result,ratio=result[0]['area']/result[1]['area'] if result[1]['area'] else None)
def layers(n):
    z=get(f'layers-{n}.json');a=z['rows'];t=take(a,'t')
    v=take(a,'V');e=take(a,'E');y=take(a,'Y')
    out=dict(n=n,thresholds={str(h):exposure(t,x) for h,x in zip(z['H'],v.T)},intervals=[])
    for l,r in [(0,.5),(.5,.8),(.5,.68),(.68,.8)]:
        m=span(t,l,r);T=t[m]
        tot=lambda k:integ(T,take(a,k)[m])
        energy=float(e[m][0]-e[m][-1])
        q=tot('Y20');u=integ(T,v[m,5])
        assert 400*u<=q+1e-10 and q<=tot('Y')+1e-10
        delta=float(take(a,'M')[m][-1]-take(a,'M')[m][0])
        b=dict(interval=[l,r],dt=float(T[1]-T[0]),net_energy_loss=energy,energy_error=energy-.01*tot('Y'),
               vol_time20=u,tight_Y20=q/400,energy_limit=energy/4,
               fraction_vorticity_loss_proxy=q/tot('Y'),M20_delta=delta,input=tot('P'),loss=tot('L'),residual=tot('R'),
               integrated_error=delta-tot('P')+tot('L')-tot('R'),max_peak=float(take(a,'peak')[m].max()))
        out['intervals'].append(b)
    return out
def cap(f,F):
    # Lower bound for normalized torus means in phase coordinates.
    if F<=0 or F>=f:return 0.
    c=(36*math.pi)**(1/3)
    s=float(min(np.linalg.svd(B,compute_uv=False)))
    return (s*max(c-6*f**(1/3),0)/(2*math.pi))**2/(3*(F**(-1/3)-f**(-1/3)))
def gates(n):
    z=get(f'volume-{n}.json');a=z['rows'];t=take(a,'t')
    out={}
    for h in a[0]['h']:
        b=[r['h'][h] for r in a];H=int(h)
        lower=np.array([.01*H*cap(q['V'],q['V2'])for q in b])
        # Every nonzero frequency is on the physical lattice. Its shortest squared length is 12.
        spec=np.array([.01*H*12*q['V2']*(1-q['V']) for q in b])
        grad=[q for q in b if 'mag'in q]
        checks=dict(gap=max(abs(q['mag']+q['dir']-q['L']) for q in grad),min_margin=min(q['mag']-.01*H*max(cap(q['V'],q['V2']),12*q['V2']*(1-q['V']))for q in grad))
        rr=[]
        for l,r in [(0,.5),(.5,.8),(.5,.68)]:
            m=span(t,l,r);T=t[m]
            f=lambda k:integ(T,take(b,k)[m])
            delta=float(take(b,'M')[m][-1]-take(b,'M')[m][0])
            budget=f('P')-f('L')+f('R')
            cauchy=math.sqrt(f('Y')*f('Q'))
            assert f('Pplus')<=cauchy+1e-10 and f('P')<=f('Pplus')+1e-12
            rr.append(dict(interval=[l,r],M_delta=delta,P=f('P'),L=f('L'),R=f('R'),M_error=delta-budget,
                 Cauchy=cauchy,positive=f('Pplus'),magnitude_floor=integ(T,np.maximum(lower,spec)[m])))
        out[h]=dict(checks=checks,intervals=rr)
    return out
def control(path):
    z=get(path);a=z['rows'];t=take(a,'t');p=take(a,'peak')
    f=take(a,'V')[:,z['H'].index(20.)]
    G=span(t,.5,.8)
    return dict(n=z['n'],dt=z['dt'],amp=z['amp'],b=z['b'],E=z['E0'],early=float(p[t<=.5].max()),
             late=float(p[G].max()),late_t=float(t[G][np.argmax(p[G])]),max_after_08=float(p[t>.8].max()),
             volume=exposure(t,f))
def run():
    assert min(Grid(128).x)==12
    res=dict(layers=[layers(n) for n in (192,256)],gates={str(n):gates(n) for n in (128,160,192,256)},
        dense={p.stem:get(p)for p in sorted(Path('.').glob('dense-*.json'))},
        controls=[control(p) for p in sorted(Path('.').glob('control-*.json'))])
    Path('audit03.json').write_text(json.dumps(res,allow_nan=False,indent=2)+'\n')
    print(res['layers'][-1])
    print(res['gates']['256']['10'])
    for c in res['controls']:print(c['n'],c['amp'],c['late'],c['volume']['blocks'][1]['area'])
if __name__=='__main__':run()
