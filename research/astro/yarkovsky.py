"""ASTRO-10: transverse non-gravitational acceleration sensitivity; not a thermal fit."""
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time
import numpy as np
from .solar import BODIES,horizons,events,SOURCE as GRAVITY
from .keyhole import EPOCH,START,END
ROOT=Path(__file__).parent
SOURCE=ROOT/"yarkovsky.cpp"
AU=149597870.7
DAY=86400.
DAYS=2922
A2=3e-14 # illustrative AU/day^2, not an estimated coefficient for Apophis
SWITCH=13 # 2029-04-14 TDB, after flyby
CASES={"zero":(0.,0.),"positive":(A2,A2),"negative":(-A2,-A2),"half_positive":(.5*A2,.5*A2),"half_negative":(-.5*A2,-.5*A2),"flip_positive":(A2,-A2),"flip_negative":(-A2,A2),"post_only":(0.,A2),"pre_only":(A2,0.)}
def acceleration(a2,r_au):
    if r_au<=0:raise ValueError("Nonpositive heliocentric distance")
    return a2*AU*1000/DAY**2/r_au**2
def track(path):
    a=np.full((DAYS+1,2,6),np.nan)
    with path.open() as f:
        for row in csv.DictReader(f):
            i=int(row["index"])
            if i not in (3,11):continue
            t=float(row["seconds"]);j=round(t/DAY)
            if not 0<=j<=DAYS or abs(t-j*DAY)>1e-5:raise ValueError("Bad sample time")
            a[j,0 if i==3 else 1]=[float(row[k]) for k in ("x","y","z","vx","vy","vz")]
    if not np.isfinite(a).all():raise ValueError("Missing daily state")
    return a[:,1]-a[:,0]
def target(ev):
    r=[e for e in ev if START<=e["seconds"]<=END]
    if not r:raise ValueError("No target-year local minimum")
    return min(r,key=lambda e:e["distance_km"])
def run(task,out,seconds=600):
    if type(task) is not dict or task:raise ValueError("ASTRO-10 accepts empty task only")
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic()
    def remaining():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-10 deadline")
        return t
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    states=[];provenance=[]
    for name,code,_ in BODIES:
        s,p=horizons(code,EPOCH,min(30,remaining()))
        if len(s)!=6 or not all(map(math.isfinite,s)):raise ValueError("Invalid JPL state")
        states.append(s);provenance.append({"body":name,**p})
    (out/"initial.json").write_text(json.dumps({"epoch_tdb":EPOCH,"states":states,"provenance":provenance},indent=2))
    def command(args):return subprocess.run(args,check=True,timeout=remaining(),capture_output=True,text=True).stdout
    with tempfile.TemporaryDirectory() as temp:
        tmp=Path(temp);exe=tmp/"yark";grav=tmp/"grav";inp=tmp/"state";tr=tmp/"track.csv";enc=tmp/"enc.csv"
        for source,target_exe in ((SOURCE,exe),(GRAVITY,grav)):
            command(["g++","-std=c++17","-O2","-Wall","-Wextra",str(source),"-o",str(target_exe)])
        inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,states))+"\n")
        def propagate(pair,fine=True,reference=False):
            args=[str(grav if reference else exe),str(inp),str(DAYS),str(.002 if fine else .02),str(2 if fine else 4),str(tr),str(enc)]
            if not reference:args.extend((str(pair[0]),str(pair[1]),str(SWITCH)))
            command(args)
            return track(tr),events(enc)
        ref,_=propagate((0,0),True,True)
        results={name:(propagate(pair,True),propagate(pair,False)) for name,pair in CASES.items()}
    zero,ze=results["zero"][0];zc,_=results["zero"][1]
    control=float(np.linalg.norm(zero[:,:3]-ref[:,:3],axis=1).max())
    rows=[];series={}
    for name,pair in CASES.items():
        (fine,fe),(coarse,ce)=results[name]
        displacement=fine[:,:3]-zero[:,:3];coarse_delta=coarse[:,:3]-zc[:,:3]
        sep=np.linalg.norm(displacement,axis=1);series[name]=sep
        err=float(np.linalg.norm(displacement-coarse_delta,axis=1).max())
        ftarget=target(fe);ctarget=target(ce);ztarget=target(ze)
        rows.append({"case":name,"a2_before_au_day2":pair[0],"a2_after_au_day2":pair[1],"separation_day12_km":float(sep[12]),"separation_day14_km":float(sep[14]),"separation_1yr_km":float(sep[365]),"separation_end_km":float(sep[-1]),"peak_separation_km":float(sep.max()),"return2036_distance_km":ftarget["distance_km"],"return2036_distance_change_km":ftarget["distance_km"]-ztarget["distance_km"],"return2036_time_change_s":ftarget["seconds"]-ztarget["seconds"],"differential_convergence_km":err,"event_convergence_km":abs((ftarget["distance_km"]-ztarget["distance_km"])-(ctarget["distance_km"]-target(results["zero"][1][1])["distance_km"]))})
    with (out/"summary.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    np.savetxt(out/"separation.csv",np.column_stack([np.arange(DAYS+1),*series.values()]),delimiter=",",header="day,"+",".join(series),comments="")
    p=results["positive"][0][0][:,:3]-zero[:,:3]
    n=results["negative"][0][0][:,:3]-zero[:,:3]
    half=results["half_positive"][0][0][:,:3]-zero[:,:3]
    scale=max(float(np.linalg.norm(p,axis=1).max()),1e-12)
    odd=float(np.linalg.norm(p+n,axis=1).max()/scale)
    linear=float(np.linalg.norm(p-2*half,axis=1).max()/scale)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(11,5.5),layout="constrained")
    t=np.arange(DAYS+1)/365.25
    for name in ("positive","negative","flip_positive","flip_negative","pre_only","post_only"):
        ax.plot(t,series[name],label=name)
    ax.set(xlabel="Years since 2029-04-01 TDB",ylabel="Position separation from zero A2 (km)",title="ASTRO-10 | Transverse acceleration sensitivity")
    ax.grid(alpha=.25);ax.legend();fig.savefig(out/"yarkovsky.png",dpi=200);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,5),layout="constrained")
    for name in ("positive","flip_positive","pre_only","post_only"):
        ax.plot(np.arange(61),series[name][:61],label=name)
    ax.axvline(SWITCH,color="gray",linestyle=":",label="Scenario switch")
    ax.set(xlabel="Days since 2029-04-01",ylabel="Position separation (km)",title="Flyby sensitivity and post-flyby coefficient change")
    ax.grid(alpha=.25);ax.legend();fig.savefig(out/"flyby_zoom.png",dpi=200);plt.close(fig)
    result={"module":"ASTRO-10","job_state":"COMPLETED","verdict":"RESEARCH_ONLY","physical_validation":False,"claims":[],"memory":{"write":"NOT_STORED"},"source":"JPL_HORIZONS","epoch_tdb":EPOCH,"a2_test_au_day2":A2,"acceleration_at_1au_m_s2":acceleration(A2,1),"switch_day":SWITCH,"propagations":19,"zero_vs_original_max_km":control,"odd_symmetry_relative":odd,"half_amplitude_linearity_relative":linear,"numerical_gate":bool(control<.1 and max(r["differential_convergence_km"] for r in rows)<.1 and max(r["event_convergence_km"] for r in rows)<.1),"cases":rows,"elapsed_s":time.monotonic()-start,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"limitations":["A2 is an illustrative constant, not a fit to observed Apophis. Sign flips are counterfactual, not predicted by ASTRO-09.","No heat diffusion, shape, spin, thermal inertia or covariance model. Fixed initial state across cases; no orbit refit.","Same Newtonian integrator at two resolutions, no independent ephemeris validation. No PPN or J2. No impact-risk inference."]}
    (out/"yarkovsky_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
