from sweep import run
from concurrent.futures import ProcessPoolExecutor
import json
if __name__=='__main__':
    nus=[1,.5,.25,.125,.08,.0625]
    tasks=[(n,.01 if n==24 else .005,nu,fam,.8) for n in [24,32,48] for nu in nus for fam in ['base','asym']]
    tasks += [(n,.005 if n==32 else .0025,nu,'triad',.8) for n in [32,48] for nu in nus]
    with ProcessPoolExecutor(max_workers=3) as ex:
        for s in ex.map(run,tasks):print(json.dumps(s),flush=True)
    tasks=[(96,.005,nu,fam,.8) for nu in [.125,.08,.0625] for fam in ['base','asym']]
    with ProcessPoolExecutor(max_workers=1) as ex:
        for s in ex.map(run,tasks):print(json.dumps(s),flush=True)
