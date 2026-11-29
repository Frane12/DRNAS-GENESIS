"""ASTRO-11.2: bounded physics operator composition, reference-model holdout."""
import csv
import datetime as dt
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time
import numpy as np
from .solar import BODIES,horizons,events,SOURCE as GRAVITY
from .relativity import analytic_precession
from .keyhole import EPOCH
from .yarkovsky import track,target,DAYS
SOURCE=Path(__file__).with_name("eih.cpp")
A2=-2.9e-14
OPERATORS=(("EIH",1),("Earth_J2",2),("Yarkovsky",4))
# Disjoint model selection and holdout epochs; no parameter fitting on holdout.
TRAIN=("2029-04-14","2030-04-01","2032-04-01")
HOLDOUT=("2031-04-01","2034-04-01","2036-04-01","2037-04-01")
def generate():
    """Enumerate compositions of admissible acceleration operators, including identity."""
    return [(sum(b for (_,b),on in zip(OPERATORS,bits) if on),[n for (n,_),on in zip(OPERATORS,bits) if on]) for bits in itertools.product((False,True),repeat=len(OPERATORS))]
def score(errors,dates):
    return math.sqrt(sum(errors[d]**2 for d in dates)/len(dates))
def run(task,out,seconds=600):
    if type(task) is not dict or task:raise ValueError("ASTRO-11.2 accepts empty task")
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic()
    def remaining():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-11.2 deadline")
        return t
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    def command(args):return subprocess.run(args,check=True,timeout=remaining(),capture_output=True,text=True).stdout
    states=[];provenance=[]
    for name,code,_ in BODIES:
        s,p=horizons(code,EPOCH,min(30,remaining()))
        if len(s)!=6 or not all(map(math.isfinite,s)):raise ValueError("Invalid JPL state")
        states.append(s);provenance.append({"body":name,**p})
    (out/"initial.json").write_text(json.dumps({"epoch_tdb":EPOCH,"states":states,"provenance":provenance},indent=2))
    with tempfile.TemporaryDirectory() as temp:
        tmp=Path(temp);exe=tmp/"eih";grav=tmp/"grav";inp=tmp/"state";tr=tmp/"track.csv";enc=tmp/"events.csv"
        for source,target_exe in ((SOURCE,exe),(GRAVITY,grav)):
            command(["g++","-std=c++17","-O2","-Wall","-Wextra","-Werror=overflow",str(source),"-o",str(target_exe)])
        mercury=[]
        theory=analytic_precession()
        for h in (1800,900,450):
            v=[float(command([str(exe),"mercury",str(h),str(m)]).split()[1]) for m in (0,1)]
            mercury.append({"step_s":h,"newton":v[0],"difference":v[1]-v[0]})
        gate=all(abs(r["newton"])<.01 and abs(r["difference"]-theory)<.05 for r in mercury)
        controls={"theory_arcsec_century":theory,"mercury":mercury,"mercury_gate":gate}
        (out/"controls.json").write_text(json.dumps(controls,indent=2))
        if not gate:return {"module":"ASTRO-11.2","job_state":"FAILED","verdict":"CONTROL_FAILED","claims":[],"physical_validation":False,**controls}
        inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,states))+"\n")
        def propagate(mask,fine=True,original=False):
            args=[str(grav if original else exe),str(inp),str(DAYS),str(.002 if fine else .02),str(2 if fine else 4),str(tr),str(enc)]
            if not original:args.extend((str(mask),str(A2)))
            command(args);return track(tr),events(enc)
        original,_=propagate(0,True,True)
        models={m:(propagate(m,True),propagate(m,False)) for m,_ in generate()}
    zero,ze=models[0][0];zc,_=models[0][1]
    zeroerr=float(np.linalg.norm(zero[:,:3]-original[:,:3],axis=1).max())
    reference={}
    for date in TRAIN+HOLDOUT:
        a,pa=horizons(BODIES[11][1],date,min(30,remaining()))
        e,pe=horizons(BODIES[3][1],date,min(30,remaining()))
        reference[date]={"day":(dt.date.fromisoformat(date)-dt.date.fromisoformat(EPOCH)).days,"relative_position":(np.array(a[:3])-np.array(e[:3])).tolist(),"provenance":[pa,pe]}
    (out/"reference.json").write_text(json.dumps(reference,indent=2))
    rows=[]
    for mask,names in generate():
        (fine,fe),(coarse,ce)=models[mask]
        delta=fine[:,:3]-zero[:,:3]
        err=float(np.linalg.norm(delta-(coarse[:,:3]-zc[:,:3]),axis=1).max())
        errors={d:float(np.linalg.norm(fine[r["day"],:3]-r["relative_position"])) for d,r in reference.items()}
        rows.append({"mask":mask,"operators":names,"selection_rmse_km":score(errors,TRAIN),"holdout_rmse_km":score(errors,HOLDOUT),"reference_errors_km":errors,"differential_convergence_km":err,"return2036_km":target(fe)["distance_km"],"eligible":bool(err<.1)})
    eligible=[r for r in rows if r["eligible"]]
    if not eligible:raise ValueError("No converged composition")
    best=min(eligible,key=lambda r:r["selection_rmse_km"])
    baseline=next(r for r in rows if r["mask"]==0)
    # No retuning or selection on holdout: compare preselected model to baseline.
    improved=best["mask"]!=0 and best["holdout_rmse_km"]<baseline["holdout_rmse_km"]
    # Construct a new diagnostic relation from operator composition: non-additivity.
    # R = delta(1+2+4) - delta(1) - delta(2) - delta(4); dimension km.
    residual=models[7][0][0][:,:3]-zero[:,:3]-sum((models[m][0][0][:,:3]-zero[:,:3] for m in (1,2,4)))
    residual_coarse=models[7][1][0][:,:3]-zc[:,:3]-sum((models[m][1][0][:,:3]-zc[:,:3] for m in (1,2,4)))
    nonadd=float(np.linalg.norm(residual,axis=1).max())
    noise=float(np.linalg.norm(residual-residual_coarse,axis=1).max())
    gate=gate and zeroerr<.1 and all(r["eligible"] for r in rows)
    with (out/"models.csv").open("w") as f:
        w=csv.writer(f);w.writerow(["mask","operators","selection_rmse_km","holdout_rmse_km","convergence_km"])
        for r in rows:w.writerow([r["mask"],"+".join(r["operators"]) or "Newton",r["selection_rmse_km"],r["holdout_rmse_km"],r["differential_convergence_km"]])
    np.savetxt(out/"nonadditivity.csv",np.column_stack([np.arange(DAYS+1),np.linalg.norm(residual,axis=1),np.linalg.norm(residual-residual_coarse,axis=1)]),delimiter=",",header="day,nonadditivity_km,convergence_km",comments="")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(11,6),layout="constrained")
    for r in rows:
        dates=sorted(reference);ax.semilogy(dates,[max(r["reference_errors_km"][d],1e-9) for d in dates],marker=".",label="+".join(r["operators"]) or "Newton")
    ax.set(ylabel="Geocentric position residual (km)",title="ASTRO-11.2 | Candidate operators vs later JPL states");ax.tick_params(axis="x",rotation=25);ax.grid(alpha=.25);ax.legend(fontsize=8);fig.savefig(out/"reference_comparison.png",dpi=200);plt.close(fig)
    result={"module":"ASTRO-11.2","job_state":"COMPLETED" if gate else "FAILED","verdict":"RESEARCH_ONLY" if gate else "CONTROL_FAILED","physical_validation":False,"claims":[],"memory":{"write":"NOT_STORED"},"source":"JPL_HORIZONS","controls":controls,"zero_vs_original_max_km":zeroerr,"numerical_gate":gate,"selection_dates":TRAIN,"holdout_dates":HOLDOUT,"candidates":rows,"selected_on_training":best,"holdout_improved_over_newton":improved,"generated_relation":{"expression":"delta(EIH+J2+Y)-delta(EIH)-delta(J2)-delta(Y)","dimension":"km","max_km":nonadd,"convergence_difference_km":noise,"resolved_above_10x_numerical_difference":nonadd>10*noise,"status":"DIAGNOSTIC_ONLY"},"elapsed_s":time.monotonic()-start,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"limitations":["EIH point-mass 1PN with Newtonian source acceleration; approximate fixed terrestrial pole, no higher harmonics, no orbital refit, no covariance.","Operator generator enumerates registered additive combinations and one diagnostic relation; not unrestricted symbolic discovery. JPL comparison is external model comparison, not independent observational validation.","A2=-2.9e-14 AU/day^2 from published estimates; held fixed, no post-flyby thermal evolution. No impact-risk inference."]}
    (out/"eih_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
