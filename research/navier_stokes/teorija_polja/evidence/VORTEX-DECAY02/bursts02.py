"""Sampled check of the signed identity and positive-part bound on eight inversion centers."""
from pathlib import Path
import numpy as np
from review02 import load
from curvature02 import eta
import json
def audit(n,a=.4,b=.8,h=1.):
    key=f'lat-{n}-0.005'
    data=load(key);d=data['rows']
    q=[r for r in load('curve-'+key) if a-1e-10<=r['t']<=b+1e-10]
    t=np.array([r['t']for r in q])
    assert abs(t[0]-a)+abs(t[-1]-b)<1e-9 and abs(np.diff(t)-.005).max()<1e-9
    rho=np.array([d[round(r['t']/data['dt'])]['rho'] for r in q])
    vel=np.array([r['speed'] for r in q])
    acc=np.array([r['acc'] for r in q])
    R=np.hypot(h,rho)
    v=vel*rho/R
    w=acc*rho/R+(h*vel)**2/R**3
    F=(R**4+2*np.maximum(v,0.)**2/eta)**.25
    rate=np.where(v>0,v*(w+eta*R**3)/(eta*R**4+2*v**2),v/R)
    cost=np.maximum(rate,0.)
    coarse=(v>0)*np.maximum(0.,w/R**2+eta*R)/(2*np.sqrt(2*eta))
    assert np.max(cost-coarse)<1e-10
    integr=lambda x:np.trapezoid(x,t,axis=0)
    change=np.log(F[-1]/F[0])
    residual=abs(change-integr(rate))
    return dict(n=n,t=[a,b],h=h,eta=eta,log_change=change.tolist(),integral=integr(rate).tolist(),
                positive=integr(cost).tolist(),larger=integr(coarse).tolist(),max_quadrature_defect=float(max(residual)))
if __name__=='__main__':
    out=[audit(n) for n in (128,160,192,256)]
    Path('bursts02.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(out[-1])
