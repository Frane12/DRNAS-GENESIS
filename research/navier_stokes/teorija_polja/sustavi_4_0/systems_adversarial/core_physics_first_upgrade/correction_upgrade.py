"""Test exact-RHS-plus-finite-step correction, without changing CORE."""
import json,sys
from pathlib import Path
import numpy as np
from ourphysics import add_features,discovery,warnings
def arrays(rows,variant):
    x,y=add_features(rows,variant)
    h=np.diff([r["t"] for r in rows]);z=np.array([r["Z"] for r in rows[:-1]])
    rhs=np.array([r["Z"]*(r["Htau"]+4*r["H"]**2)/2 for r in rows[:-1]])
    delta=h*np.sqrt(2*z)
    old=np.array([r["P"]-r["D"] for r in rows[:-1]])
    actual_next=np.array([r["P"]-r["D"] for r in rows[1:]])
    return x,y,rhs,delta,h,z,old,actual_next
def metrics(pred,rows):
    _,y,rhs,de,h,z,old,nxt=arrays(rows,"native")
    norm=np.linalg.norm(y)
    nextpred=old+h*(2*z)**2*pred
    misses=int(np.sum((y*pred<0)&(abs(y)>1e-10)&(abs(pred)>1e-10)))
    growthmiss=int(np.sum((nxt*nextpred<0)&(abs(nxt)>1e-10)&(abs(nextpred)>1e-10)))
    return dict(relative_l2=float(np.linalg.norm(pred-y)/max(norm,1e-10)),acceleration_sign_misses=misses,next_growth_sign_misses=growthmiss,intervals=len(y),initial_observed=float(y[0]),initial_prediction=float(pred[0]))
def main(folder):
    folder=Path(folder);source=json.load(open(folder/'base_base.json'))['rows'];cut=3*(len(source)-1)//5
    output=dict(scope="research only; frozen source prefix coefficients",split=cut,models={},metrics={})
    # Train original CORE expressions on the residual target, not future RHS.
    for variant in ("native","geometry","geometry_plus"):
        xx,y,rhs,de,*_=arrays(source[:cut+1],variant)
        fit=discovery.synthesize(xx,(y-rhs)/de)
        output['models'][variant]=fit
    for p in sorted(folder.glob('*.json')):
        if not (p.stem.startswith(('base_','strong_','visc_')) and p.stem.endswith(('_base','_time','_space'))):continue
        d=json.load(open(p));rows=d['rows'] if p.stem.endswith('_base') else d['rows'][::2]
        if p.stem.startswith('base_'):rows=rows[cut:]
        x,y,rhs,de,*_=arrays(rows,"native")
        vv=dict(rhs_baseline=metrics(rhs,rows),zero_acceleration=metrics(np.zeros_like(rhs),rows))
        for variant,model in output['models'].items():
            if model is not None:
                x,*_=arrays(rows,variant)
                for k,v in model['models'].items():
                    vv[variant+'_'+k]=metrics(rhs+de*discovery.predict(v,x),rows)
        output['metrics'][p.stem]=vv
    (folder/'correction_upgrade.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    print(json.dumps(output,indent=2,allow_nan=False))
if __name__=="__main__":main(sys.argv[1])
