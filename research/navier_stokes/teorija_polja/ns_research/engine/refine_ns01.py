"""Manual matched refinement; research only, no proof-memory writes."""
import argparse
from pathlib import Path
import math
import numpy as np
from common import save
from capture_run import compute
import autoflag

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,choices=[48,64,96,128],required=True)
    p.add_argument('--steps',type=int,choices=[220,440,800,1600],default=220)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--T',type=float,default=1.1)
    p.add_argument('--nu',default='1/100')
    p.add_argument('--amplitude',type=float,default=2)
    a=p.parse_args()
    if not 0<a.T<=4 or not 0<a.amplitude<=4: p.error('research bounds')
    # Observe the actual unified solver at every step, fail closed on a
    # conservative sampled advective CFL screen. Not a stability proof.
    base=autoflag.load_base()
    original=base.run
    cfl=[]
    def wrapped(*args,**kwargs):
        observer=kwargs['observer']
        def audit(row,ah,u,w,sw,lap,k,mask,q,dt,visc):
            value=float(dt*np.max(np.sum(np.abs(u),axis=0))*a.n/(2*math.pi))
            cfl.append(value)
            if not math.isfinite(value) or value>0.5:
                raise ValueError('CFL screen failed; repeat matched grids with smaller dt')
            observer(row,ah,u,w,sw,lap,k,mask,q,dt,visc)
        kwargs['observer']=audit
        return original(*args,**kwargs)
    # capture_run calls load_base again; use this same module instance.
    autoflag.load_base=lambda:base
    base.run=wrapped
    spec=dict(case='tg',n=a.n,nu=a.nu,T=a.T,steps=a.steps,amplitude=a.amplitude,seed=17)
    report=compute(a.out,spec)
    report.update(sampled_cfl_max=max(cfl),scope='RESEARCH_ONLY',regularity_R3='OPEN')
    save(a.out/'refine_report.json',report)
    print(report)

if __name__=='__main__':
    main()
