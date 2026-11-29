"""ASTRO-15 falsification: frozen ASTRO-14 replay and matched cross-object comparisons."""
import argparse
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time
import numpy as np
from scipy.optimize import lsq_linear
from .solar import BODIES,horizons,events
from .yarkovsky import track,DAYS
from .relativity import analytic_precession
from .reconstruct import STATE_SCALE,A2_SCALE,RAD_SCALE,STATE_BOUND,A2_BOUND,RAD_BOUND,symbolic_check
SOURCE=Path(__file__).with_name("reconstruct.cpp")
EPOCH="2029-04-01"
NEW_DATES=("2029-06-01","2030-10-01","2032-10-01","2035-07-01","2037-02-01")
TRANSFER_TRAIN=("2029-05-01","2029-10-01","2030-05-01","2031-05-01","2032-05-01","2033-05-01")
TRANSFER_TEST=("2029-07-01","2030-01-01","2031-10-01","2033-10-01","2035-10-01","2037-02-01")
OBJECTS={"Apophis":"99942;","Bennu":"101955;","Ryugu":"162173;"}
def idx(date,epoch):return (dt.date.fromisoformat(date)-dt.date.fromisoformat(epoch)).days
def rmse(a,b):return float(np.sqrt(np.mean(np.sum((a-b).reshape(-1,3)**2,axis=1))))
def frozen(f):
    selection=json.loads((f/"selection.json").read_text())
    initial=json.loads((f/"initial.json").read_text())
    assert initial["epoch_tdb"]==EPOCH
    winner=selection["winner"]
    expected=[-1.2730115123335388,-.7195198925442522,-.6079465602299833,.08763765366821664,.0316571996166667,-.007515051721474513,-2.9346559808548034,.7594093248279266]
    if winner["radial_power"]!=3 or winner["transverse_power"]!=2 or not np.allclose(winner["parameters"],expected,rtol=0,atol=1e-8):raise ValueError("Frozen winner does not match recorded run")
    other=min((x for x in selection["candidates"] if x["name"]=="state_and_force" and x["radial_power"]==2 and x["transverse_power"]==2),key=lambda x:x["train_rmse_km"])
    return initial["states"],{2:other["parameters"],3:winner["parameters"]}
def run(out,old,seconds=600):
    start=time.monotonic();out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    def left():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-15 deadline")
        return t
    def cmd(args):return subprocess.run(args,check=True,timeout=left(),capture_output=True,text=True).stdout
    sym=symbolic_check(out,min(35,left()*.15))
    states0,params=frozen(Path(old))
    # For pure radiation, power crossing spheres must be constant: r^2 F(r).
    # Dimensionless ratio at twice reference radius is 1 for p=2, 1/2 for p=3.
    flux_check={str(p):2.0**(2-p) for p in (2,3)}
    provenance=[];earth_cache={};planet_cache={};count=0
    def state(code,date):
        s,p=horizons(code,date,min(30,left()))
        if len(s)!=6 or not all(map(math.isfinite,s)):raise ValueError("Invalid JPL state")
        provenance.append({"code":code,"date":date,**p})
        return s
    def earth(date):
        if date not in earth_cache:earth_cache[date]=state("399",date)
        return earth_cache[date]
    def initial(name,epoch):
        if epoch not in planet_cache:
            planet_cache[epoch]=[earth(epoch) if code=="399" else state(code,epoch) for _,code,_ in BODIES[:-1]]
        return [s.copy() for s in planet_cache[epoch]]+[state(OBJECTS[name],epoch)]
    def ref(name,dates):
        return {d:(np.array(state(OBJECTS[name],d))-np.array(earth(d)))[:3] for d in dates}
    def vec(a,dates,epoch):return np.concatenate([a[idx(d,epoch),:3] for d in dates])
    def refvec(r):return np.concatenate(list(r.values()))
    zero=np.zeros(8)
    outcomes=[]
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td);exe=tmp/"astro15";inp=tmp/"state";tr=tmp/"track.csv";enc=tmp/"events.csv"
        cmd(["g++","-std=c++17","-O2","-Wall","-Wextra","-Werror=overflow",str(SOURCE),"-o",str(exe)])
        m=[float(cmd([str(exe),"mercury","450",str(k)]).split()[1]) for k in (0,1)]
        if abs(m[1]-m[0]-analytic_precession())>.05 or abs(m[0])>.01:raise ValueError("Mercury gate failed")
        def prop(states,p,power,fine=True):
            nonlocal count
            p=np.asarray(p,dtype=float)
            if p.shape!=(8,) or not np.isfinite(p).all() or np.max(np.abs(p[:6]))>STATE_BOUND+1e-7 or abs(p[6])>A2_BOUND+1e-7 or not 0<=p[7]<=RAD_BOUND+1e-7:raise ValueError("Invalid parameters")
            if len(states)!=12 or any(len(s)!=6 or not all(map(math.isfinite,s)) for s in states):raise ValueError("Invalid initial state")
            st=[s.copy() for s in states];st[-1]=(np.array(st[-1])+p[:6]*STATE_SCALE).tolist()
            inp.write_text("12 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,st))+"\n")
            cmd([str(exe),str(inp),str(DAYS),str(.002 if fine else .02),str(2 if fine else 4),str(tr),str(enc),"7",str(p[6]*A2_SCALE),str(p[7]*RAD_SCALE),str(power),"2"])
            count+=1;return track(tr)
        def evaluate(label,name,epoch,states,ps,dates,fit_errors=None):
            # No fitting occurs inside evaluation. Compute models before requesting target states.
            paths={p:prop(states,ps[p],p if p else 2) for p in (0,2,3)}
            coarse={p:prop(states,ps[p],p if p else 2,False) for p in (0,2,3)}
            rr=ref(name,dates);y=refvec(rr)
            scores={}
            for p in (0,2,3):
                a=paths[p];b=coarse[p]
                scores[str(p)]={"rmse_km":rmse(vec(a,dates,epoch),y),"errors_km":{d:float(np.linalg.norm(a[idx(d,epoch),:3]-rr[d])) for d in dates},"numerical_difference_at_test_max_km":max(float(np.linalg.norm(a[idx(d,epoch),:3]-b[idx(d,epoch),:3])) for d in dates),"max_daily_convergence_km":float(np.linalg.norm(a[:,:3]-b[:,:3],axis=1).max()),"parameters":list(map(float,ps[p]))}
            gap=scores["2"]["rmse_km"]-scores["3"]["rmse_km"]
            resolution=scores["2"]["numerical_difference_at_test_max_km"]+scores["3"]["numerical_difference_at_test_max_km"]
            return {"case":label,"object":name,"epoch":epoch,"dates":dates,"models":scores,"train_rmse_km":fit_errors,"p3_minus_p2_advantage_km":gap,"comparison":"P3_LOWER" if gap>resolution else "P2_LOWER" if gap<-resolution else "UNRESOLVED_AT_TESTED_RESOLUTION"}
        outcomes.append(evaluate("frozen_original_epoch","Apophis",EPOCH,states0,{0:zero,**params},NEW_DATES))
        restart="2030-01-01"
        restart_params={0:zero}
        for p in (2,3):restart_params[p]=np.r_[np.zeros(6),np.asarray(params[p])[6:]]
        outcomes.append(evaluate("fresh_epoch_frozen_force_parameters","Apophis",restart,initial("Apophis",restart),restart_params,NEW_DATES[1:]))
        # Cross-object transfer tests transfer only the exponent family, not physical coefficients.
        for name in ("Bennu","Ryugu"):
            st=initial(name,EPOCH);training=ref(name,TRANSFER_TRAIN);y=refvec(training)
            b=vec(prop(st,zero,2),TRANSFER_TRAIN,EPOCH);cols=[]
            for k in range(7):
                q=zero.copy();q[k]=1
                cols.append((vec(prop(st,q,2),TRANSFER_TRAIN,EPOCH)-vec(prop(st,-q,2),TRANSFER_TRAIN,EPOCH))/2)
            ps={0:zero};fits={}
            lo=np.array([-STATE_BOUND]*6+[-A2_BOUND,0.]);hi=np.array([STATE_BOUND]*6+[A2_BOUND,RAD_BOUND])
            for p in (2,3):
                q=zero.copy();q[7]=1
                matrix=np.column_stack(cols+[vec(prop(st,q,p),TRANSFER_TRAIN,EPOCH)-b])
                fit=lsq_linear(matrix,y-b,bounds=(lo,hi),tol=1e-10,max_iter=200)
                if not fit.success:raise ValueError("Bounded fit failed")
                ps[p]=fit.x
                fits[str(p)]=rmse(vec(prop(st,fit.x,p),TRANSFER_TRAIN,EPOCH),y)
            outcomes.append(evaluate("cross_object_matched_training",name,EPOCH,st,ps,TRANSFER_TEST,fits))
    (out/"reference_provenance.json").write_text(json.dumps(provenance,indent=2,allow_nan=False))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(11,5.5),layout="constrained")
    x=np.arange(len(outcomes));width=.24
    for i,(key,label) in enumerate((("0","EIH+J2"),("2","r^-2"),("3","r^-3"))):
        ax.bar(x+(i-1)*width,[max(q["models"][key]["rmse_km"],1e-8) for q in outcomes],width,label=label)
    ax.set_yscale("log");ax.set_xticks(x,["Apophis frozen","Apophis restart","Bennu","Ryugu"]);ax.set(ylabel="Held-out geocentric position RMSE (km)",title="ASTRO-15 | Falsification and cross-object transfer");ax.legend();ax.grid(axis="y",alpha=.2);fig.savefig(out/"falsification.png",dpi=220);plt.close(fig)
    result={"module":"ASTRO-15","job_state":"COMPLETED","verdict":"RESEARCH_ONLY","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"symbolic":sym,"mercury_arcsec_century":m[1]-m[0],"propagations":count,"pure_isotropic_radiation_flux_at_2AU_over_1AU":flux_check,"pure_radiation_p3_admissible_under_constant_properties":False,"outcomes":outcomes,"p3_empirical_advantage_all_cases":all(r["comparison"]=="P3_LOWER" for r in outcomes),"numerical_gate":all(v["max_daily_convergence_km"]<1 for r in outcomes for v in r["models"].values()),"elapsed_s":time.monotonic()-start,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"limitations":["Frozen previous state and fits retrieved from ASTRO-14 artifact; new JPL states may come from updated orbit solutions. No raw observational covariance.","Restart uses fresh initial states without transplanting epoch-specific state corrections. Transfer fits coefficients separately on each asteroid, only exponent families transfer.","Tested numerical convergence is not a rigorous error bound. Finite candidate set, correlated JPL model reference, no independent physical validation. No certified NEMESIS/NHC proof, no risk inference."]}
    (out/"falsification_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",default="runs/falsification");p.add_argument("--frozen",required=True);p.add_argument("--seconds",type=float,default=600);a=p.parse_args()
    if not math.isfinite(a.seconds) or not 0<a.seconds<=600:raise ValueError("Invalid deadline")
    r=run(a.out,a.frozen,a.seconds);print(json.dumps(r,indent=2,allow_nan=False));raise SystemExit(not r["numerical_gate"])
