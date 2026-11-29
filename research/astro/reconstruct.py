"""ASTRO-14: bounded model reconstruction, fresh epoch split; research only."""
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import numpy as np
from scipy.optimize import lsq_linear
from .solar import BODIES,horizons,events
from .keyhole import EPOCH
from .yarkovsky import track,target,DAYS
from .relativity import analytic_precession
from .light import rad
ROOT=Path(__file__).resolve().parents[2]
SOURCE=Path(__file__).with_name("reconstruct.cpp")
TRAIN=("2029-04-03","2029-04-10","2029-04-15","2029-05-15","2030-07-01","2032-07-01")
HOLDOUT=("2029-04-12","2029-04-16","2029-09-01","2031-07-01","2034-07-01","2036-07-01")
STATE_SCALE=np.array([.01,.01,.01,1e-7,1e-7,1e-7])
RAD_SCALE=1e-11
A2_SCALE=1e-14
# Upper bounds are research choices, not observational covariance.
STATE_BOUND=10.
A2_BOUND=10.
RAD_BOUND=3.
def day(date):
    return (dt.date.fromisoformat(date)-dt.date.fromisoformat(EPOCH)).days

def symbolic_check(out,seconds):
    v=lambda n:["var",n]
    # Construct candidate laws from a dimensionless distance ratio; no fitted power treated as law.
    expressions=[]
    for p in (1,2,3):
        for name in ("A","B"):
            expressions.append(["mul",v(name),["pow",["div",v("AU"),v("r")],p]])
    p={"schema_version":"1.0","action":"execute","user_message":"ASTRO-14 dimensional operator generation","summary":"Generate weak-force candidate laws","assumptions":["Positive heliocentric radius; empirical alternatives, not physical discoveries."],"task":{"kind":"symbolic_research","task":{"variables":{"A":[1,0,-2],"B":[1,0,-2],"AU":[1,0,0],"r":[1,0,0]},"expressions":expressions,"seeds":expressions,"budget":60,"rounds":1}}}
    request=out/"symbolic_request.json";request.write_text(json.dumps(p))
    proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(request),"--seconds",str(seconds),"--out",str(out/"symbolic")],cwd=ROOT,check=True,timeout=seconds+5,capture_output=True,text=True)
    r=json.loads(proc.stdout);sr=r["symbolic_research"]
    if r["job_state"]!="COMPLETED" or sr["claims"] or len(sr["expressions"])<6:raise ValueError("Symbolic control failed")
    if any(e["dimension"][:3]!=[1,0,-2] or e["shape"]!=[] for e in sr["expressions"][:6]):raise ValueError("Candidate acceleration dimension mismatch")
    (out/"symbolic_receipt.json").write_text(json.dumps(r,indent=2))
    return {"attempts":sr["attempts"],"generated":sr["generated_unique"],"rejected":sr["rejected"],"dimensional_gate":True,"candidate_laws":[e["expression"] for e in sr["expressions"][:6]]}

def run(out,seconds=600):
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic();out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    def left():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("Shared deadline")
        return t
    sym=symbolic_check(out,min(45,left()*.2))
    states=[];provenance=[]
    for name,code,_ in BODIES:
        s,p=horizons(code,EPOCH,min(30,left()))
        if len(s)!=6 or not all(map(math.isfinite,s)):raise ValueError("Invalid initial state")
        states.append(s);provenance.append({"body":name,**p})
    (out/"initial.json").write_text(json.dumps({"epoch_tdb":EPOCH,"states":states,"provenance":provenance},indent=2))
    def get_reference(dates):
        result={}
        for date in dates:
            a,pa=horizons(BODIES[11][1],date,min(30,left()));e,pe=horizons(BODIES[3][1],date,min(30,left()))
            relative=(np.array(a)-np.array(e)).tolist()
            if len(relative)!=6 or not all(map(math.isfinite,relative)):raise ValueError("Invalid reference")
            result[date]={"day":day(date),"relative":relative,"provenance":[pa,pe]}
        return result
    training=get_reference(TRAIN)
    (out/"train_reference.json").write_text(json.dumps(training,indent=2))
    def vec(track,ref):
        return np.concatenate([track[q["day"],:3] for q in ref.values()])
    def refvec(ref):
        return np.concatenate([q["relative"][:3] for q in ref.values()])
    y=refvec(training)
    def rmse(x,y):return float(np.sqrt(np.mean(np.sum((x-y).reshape(-1,3)**2,axis=1))))
    count=0
    def command(args):return subprocess.run(args,check=True,timeout=left(),capture_output=True,text=True).stdout
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td);exe=tmp/"reconstruct";inp=tmp/"state";tr=tmp/"track.csv";enc=tmp/"events.csv"
        command(["g++","-std=c++17","-O2","-Wall","-Wextra","-Werror=overflow",str(SOURCE),"-o",str(exe)])
        m=[float(command([str(exe),"mercury","450",str(k)]).split()[1]) for k in (0,1)]
        if abs(m[1]-m[0]-analytic_precession())>.05 or abs(m[0])>.01:raise ValueError("Mercury control failed")
        def propagate(p,rpow=2,tpow=2,fine=True):
            nonlocal count
            p=np.array(p,dtype=float)
            if p.shape!=(8,) or not np.isfinite(p).all() or np.max(np.abs(p[:6]))>STATE_BOUND+1e-7 or not -A2_BOUND-1e-7<=p[6]<=A2_BOUND+1e-7 or not 0<=p[7]<=RAD_BOUND+1e-7:raise ValueError("Parameter outside bounds")
            st=[s.copy() for s in states]
            st[11]=(np.array(st[11])+p[:6]*STATE_SCALE).tolist()
            inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,st))+"\n")
            command([str(exe),str(inp),str(DAYS),str(.002 if fine else .02),str(2 if fine else 4),str(tr),str(enc),"7",str(p[6]*A2_SCALE),str(p[7]*RAD_SCALE),str(rpow),str(tpow)])
            count+=1
            return track(tr),events(enc)
        zero=np.zeros(8)
        baseline,be=propagate(zero)
        expanded_p=np.array([0,0,0,0,0,0,-2.9,rad(170,2200,1.3)/RAD_SCALE])
        expanded,ee=propagate(expanded_p)
        b=vec(baseline,training)
        # Fixed, documented basis; derivative estimates are used to propose, not certify, fits.
        cols=[]
        for k in range(6):
            p=zero.copy();p[k]=1
            plus,_=propagate(p);minus,_=propagate(-p)
            cols.append((vec(plus,training)-vec(minus,training))/2)
        thermal={};radiation={}
        for n in (1,2,3):
            p=zero.copy();p[6]=1
            plus,_=propagate(p,2,n);minus,_=propagate(-p,2,n)
            thermal[n]=(vec(plus,training)-vec(minus,training))/2
            p=zero.copy();p[7]=1
            plus,_=propagate(p,n,2)
            radiation[n]=vec(plus,training)-b
        candidates=[{"name":"baseline","parameters":zero.tolist(),"radial_power":2,"transverse_power":2,"active":[],"train_rmse_km":rmse(b,y)},{"name":"fixed_expanded","parameters":expanded_p.tolist(),"radial_power":2,"transverse_power":2,"active":[],"train_rmse_km":rmse(vec(expanded,training),y)}]
        # Search only training data; bound position/velocity and nonnegative radial pressure.
        for rp,tp,active in [(2,2,list(range(6)))]+[(r,t,[6,7]) for r in (1,2,3) for t in (1,2,3)]+[(r,t,list(range(8))) for r in (1,2,3) for t in (1,2,3)]:
            full=np.column_stack(cols+[thermal[tp],radiation[rp]])
            lo=np.array([-STATE_BOUND]*6+[-A2_BOUND,0.]);hi=np.array([STATE_BOUND]*6+[A2_BOUND,RAD_BOUND])
            fit=lsq_linear(full[:,active],y-b,bounds=(lo[active],hi[active]),tol=1e-10,max_iter=200)
            p=zero.copy();p[active]=fit.x
            if not fit.success or not np.isfinite(p).all():continue
            f,_=propagate(p,rp,tp)
            candidates.append({"name":"state_only" if len(active)==6 else ("force_only" if len(active)==2 else "state_and_force"),"parameters":p.tolist(),"radial_power":rp,"transverse_power":tp,"active":active,"train_rmse_km":rmse(vec(f,training),y),"linearized_train_rmse_km":rmse(b+full@p,y),"design_singular_values":np.linalg.svd(full[:,active],compute_uv=False).tolist()})
        # Freeze selection BEFORE fetching held-out dates. No selection using held-out errors.
        winner=min(candidates,key=lambda c:(c["train_rmse_km"],len(c["active"]),c["radial_power"],c["transverse_power"]))
        (out/"selection.json").write_text(json.dumps({"candidates":candidates,"winner":winner},indent=2,allow_nan=False))
        selected,se=propagate(winner["parameters"],winner["radial_power"],winner["transverse_power"])
        selected_coarse,_=propagate(winner["parameters"],winner["radial_power"],winner["transverse_power"],False)
        base_coarse,_=propagate(zero,2,2,False)
    hold=get_reference(HOLDOUT)
    (out/"holdout_reference.json").write_text(json.dumps(hold,indent=2))
    hy=refvec(hold)
    rows=[]
    for name,a in (("baseline",baseline),("fixed_expanded",expanded),("selected",selected)):
        errors={d:float(np.linalg.norm(a[q["day"],:3]-np.array(q["relative"][:3]))) for d,q in hold.items()}
        rows.append({"model":name,"holdout_rmse_km":rmse(vec(a,hold),hy),"holdout_errors_km":errors,"train_rmse_km":rmse(vec(a,training),y)})
    diff=selected[:,:3]-baseline[:,:3]
    coarse_delta=selected_coarse[:,:3]-base_coarse[:,:3]
    numerical=float(np.linalg.norm(diff-coarse_delta,axis=1).max())
    absolute=float(np.linalg.norm(selected[:,:3]-selected_coarse[:,:3],axis=1).max())
    gate=bool(numerical<.1 and absolute<1)
    np.savetxt(out/"trajectory.csv",np.column_stack([np.arange(DAYS+1),baseline[:,:3],expanded[:,:3],selected[:,:3]]),delimiter=",",header="day,base_x,base_y,base_z,expanded_x,expanded_y,expanded_z,selected_x,selected_y,selected_z",comments="")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(11,5.5),layout="constrained")
    for r in rows:ax.semilogy(HOLDOUT,[max(r["holdout_errors_km"][d],1e-9) for d in HOLDOUT],marker="o",label=r["model"])
    ax.set(ylabel="JPL geocentric position residual (km)",title="DRNAS ASTRO-14 | Frozen model holdout");ax.tick_params(axis="x",rotation=25);ax.grid(alpha=.25);ax.legend();fig.savefig(out/"holdout.png",dpi=220);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,5),layout="constrained")
    t=np.arange(DAYS+1)/365.25
    ax.plot(t,np.linalg.norm(expanded[:,:3]-baseline[:,:3],axis=1),label="Fixed expanded")
    ax.plot(t,np.linalg.norm(diff,axis=1),label="Selected")
    ax.set(xlabel="Years since 2029-04-01 TDB",ylabel="Separation from baseline (km)",title="ASTRO-14 | Nominal trajectory differences");ax.grid(alpha=.25);ax.legend();fig.savefig(out/"trajectory.png",dpi=220);plt.close(fig)
    result={"module":"ASTRO-14","job_state":"COMPLETED" if gate else "FAILED","verdict":"RESEARCH_ONLY" if gate else "CONTROL_FAILED","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"symbolic":sym,"mercury_arcsec_century":m[1]-m[0],"train_dates":TRAIN,"holdout_dates":HOLDOUT,"candidate_count":len(candidates),"propagations":count,"winner":winner,"results":rows,"holdout_improved":rows[2]["holdout_rmse_km"]<rows[0]["holdout_rmse_km"],"max_differential_convergence_km":numerical,"max_absolute_convergence_km":absolute,"numerical_gate":gate,"nominal_closest_km":min(se,key=lambda x:x["distance_km"])["distance_km"],"state_correction_km":(np.array(winner["parameters"][:3])*STATE_SCALE[:3]).tolist(),"velocity_correction_km_s":(np.array(winner["parameters"][3:6])*STATE_SCALE[3:]).tolist(),"A2_au_day2":winner["parameters"][6]*A2_SCALE,"radiation_1au_m_s2":winner["parameters"][7]*RAD_SCALE,"elapsed_s":time.monotonic()-start,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"limitations":["Fit to JPL model states, not original astrometric observations; no observational covariance or inferred physical parameters.","Finite discrete candidate exponents and bounded linearized fit with nonlinear rerun; not global optimization or free symbolic discovery.","Alternative powers are empirical hypotheses only, not new laws. State corrections can absorb model discrepancy. Dates from one correlated ephemeris; holdout is not independent observation. No impact-risk claim."]}
    (out/"reconstruction_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--out",default="runs/reconstruction");p.add_argument("--seconds",type=float,default=600);a=p.parse_args()
    r=run(a.out,a.seconds);print(json.dumps(r,indent=2,allow_nan=False));raise SystemExit(r["job_state"]!="COMPLETED")
