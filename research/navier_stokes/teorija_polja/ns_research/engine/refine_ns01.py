"""Manual matched refinement; research only, no proof-memory writes."""
import argparse
from pathlib import Path
import math
import hashlib
import json
import subprocess
import numpy as np
from common import save
from capture_run import compute
import autoflag
from modal_output import ModalOutput

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,choices=[48,64,96,128],required=True)
    p.add_argument('--steps',type=int,choices=[220,440,800,1600],default=220)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--T',type=float,default=1.1)
    p.add_argument('--nu',default='1/100')
    p.add_argument('--amplitude',type=float,default=2)
    p.add_argument('--modal-start',type=int,default=None)
    p.add_argument('--modal-stop',type=int,default=None)
    p.add_argument('--modal-max-mib',type=int,default=4096)
    a=p.parse_args()
    if not 0<a.T<=4 or not 0<a.amplitude<=4: p.error('research bounds')
    spec=dict(case='tg',n=a.n,nu=a.nu,T=a.T,steps=a.steps,amplitude=a.amplitude,seed=17)
    if (a.modal_start is None) != (a.modal_stop is None):
        p.error('supply both --modal-start and --modal-stop')
    modal=None
    if a.modal_start is not None:
        spec['modal_interval']=dict(start=a.modal_start,stop=a.modal_stop,max_mib=a.modal_max_mib)
        cwd=Path(__file__).resolve().parent
        def git(*args):
            return subprocess.check_output(['git',*args],cwd=cwd,text=True).strip()
        if git('status','--porcelain','--untracked-files=no'):
            p.error('modal provenance requires a clean tracked worktree')
        provenance=dict(head=git('rev-parse','HEAD'),
                        engine_tree=git('rev-parse','HEAD:research/navier_stokes/teorija_polja/ns_research/engine'),
                        config=spec, config_sha256=hashlib.sha256(json.dumps(spec,sort_keys=True,separators=(',',':')).encode()).hexdigest())
        modal=ModalOutput(a.out/'modal',a.n,a.steps,a.T/a.steps,a.modal_start,a.modal_stop,a.modal_max_mib,provenance)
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
            if modal is not None:
                modal.observe(len(cfl)-1,row['t'],ah,mask)
        kwargs['observer']=audit
        return original(*args,**kwargs)
    # capture_run calls load_base again; use this same module instance.
    autoflag.load_base=lambda:base
    base.run=wrapped
    report=compute(a.out,spec)
    if modal is not None:
        report['modal_output']=dict(manifest='modal/manifest.json',samples=len(modal.finish()['states']))
    report.update(sampled_cfl_max=max(cfl),scope='RESEARCH_ONLY',regularity_R3='OPEN')
    save(a.out/'refine_report.json',report)
    print(report)

if __name__=='__main__':
    main()
