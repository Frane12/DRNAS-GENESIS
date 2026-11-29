"""ASTRO-11: leading solar 1PN correction and independent reference comparisons."""
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time
import datetime as dt
import numpy as np
from .solar import BODIES,horizons,events,SOURCE as GRAVITY
from .keyhole import EPOCH,START,END
from .yarkovsky import track,target,DAYS
ROOT=Path(__file__).parent
SOURCE=ROOT/"relativity.cpp"
C=299792.458
MU=BODIES[0][2]
def analytic_precession(a=57909050.,e=.20563):
    period=2*math.pi*math.sqrt(a**3/MU)
    return 6*math.pi*MU/(C*C*a*(1-e*e))*180/math.pi*3600*(36525*86400)/period
def independent_precession():
    """Independent DOP853 Cartesian integration and event-root slope fit."""
    from scipy.integrate import solve_ivp
    a,e=57909050.,.20563
    rp=a*(1-e)
    period=2*math.pi*math.sqrt(a**3/MU)
    rates=[]
    for mode in (0,1):
        def f(t,s):
            r,v=s[:2],s[2:]
            q=np.linalg.norm(r)
            acc=-MU*r/q**3
            if mode:
                acc+=MU/(C*C*q**3)*((4*MU/q-np.dot(v,v))*r+4*np.dot(r,v)*v)
            return np.r_[v,acc]
        def peri(t,s):
            return np.dot(s[:2],s[2:])
        peri.direction=1
        sol=solve_ivp(f,(0,10*365.25*86400),np.array([rp,0,0,math.sqrt(MU*(1+e)/rp)]),method="DOP853",rtol=2e-13,atol=[1e-6,1e-6,1e-12,1e-12],max_step=period/100,events=peri)
        if not sol.success or len(sol.t_events[0])<40:
            raise RuntimeError("Independent Mercury integration failed")
        y=sol.y_events[0]
        angle=np.unwrap(np.arctan2(y[:,1],y[:,0]))
        slope=np.polyfit(sol.t_events[0],angle,1)[0]
        rates.append(float(slope*36525.0*86400.0*180/math.pi*3600))
    return {"newton_arcsec_century":rates[0],"pn_arcsec_century":rates[1],"difference_arcsec_century":rates[1]-rates[0]}

def mercury_gate(mercury, independent, theory):
    values=[r["difference_arcsec_century"] for r in mercury]
    return all(math.isfinite(v) and abs(v-theory)<.05 for v in values+[independent["difference_arcsec_century"]]) and abs(values[-1]-independent["difference_arcsec_century"])<.01 and max(values)-min(values)<.01 and all(abs(r["newton_arcsec_century"])<.01 for r in mercury) and abs(independent["newton_arcsec_century"])<.01

def run(task,out,seconds=600):
    if type(task) is not dict or task:raise ValueError("ASTRO-11 accepts empty task")
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic()
    def remaining():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-11 deadline")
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
        tmp=Path(temp);exe=tmp/"pn";grav=tmp/"grav";inp=tmp/"state";tr=tmp/"track.csv";enc=tmp/"events.csv"
        for source,target_exe in ((SOURCE,exe),(GRAVITY,grav)):
            command(["g++","-std=c++17","-O2","-Wall","-Wextra","-Werror=overflow",str(source),"-o",str(target_exe)])
        mercury=[]
        for h in (1800,900,450):
            v=[command([str(exe),"mercury",str(h),str(mode)]).split() for mode in (0,1)]
            mercury.append({"step_s":h,"newton_arcsec_century":float(v[0][1]),"pn_arcsec_century":float(v[1][1]),"difference_arcsec_century":float(v[1][1])-float(v[0][1]),"pericenters":int(v[1][0])})
        independent=independent_precession()
        theory=analytic_precession()
        passed=mercury_gate(mercury,independent,theory)
        controls={"mercury_analytic_arcsec_century":theory,"mercury":mercury,"independent_dop853":independent,"mercury_gate":passed}
        (out/"mercury_verification.json").write_text(json.dumps(controls,indent=2,allow_nan=False))
        if not passed:
            return {"module":"ASTRO-11.1","job_state":"FAILED","verdict":"CONTROL_FAILED","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},**controls}
        inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,states))+"\n")
        def propagate(mode,fine=True,reference=False):
            args=[str(grav if reference else exe),str(inp),str(DAYS),str(.002 if fine else .02),str(2 if fine else 4),str(tr),str(enc)]
            if not reference:args.append(str(mode))
            command(args);return track(tr),events(enc)
        ref,_=propagate(0,True,True)
        modes={m:(propagate(m,True),propagate(m,False)) for m in (0,1,2)}
    zero,ze=modes[0][0];zc,_=modes[0][1]
    control=float(np.linalg.norm(zero[:,:3]-ref[:,:3],axis=1).max())
    rows=[];series={}
    for mode,name in ((0,"Newton"),(1,"solar_1PN_all"),(2,"solar_1PN_asteroid_only")):
        (fine,fe),(coarse,ce)=modes[mode]
        delta=fine[:,:3]-zero[:,:3];sep=np.linalg.norm(delta,axis=1);series[name]=sep
        err=float(np.linalg.norm(delta-(coarse[:,:3]-zc[:,:3]),axis=1).max())
        ftarget=target(fe);ztarget=target(ze)
        rows.append({"case":name,"separation_day13_km":float(sep[13]),"separation_1yr_km":float(sep[365]),"separation_end_km":float(sep[-1]),"peak_separation_km":float(sep.max()),"return2036_distance_km":ftarget["distance_km"],"return2036_distance_change_km":ftarget["distance_km"]-ztarget["distance_km"],"return2036_time_change_s":ftarget["seconds"]-ztarget["seconds"],"differential_convergence_km":err})
    reference=[]
    for date in ("2029-04-14","2030-04-01","2036-04-01","2037-04-01"):
        day=(dt.date.fromisoformat(date)-dt.date.fromisoformat(EPOCH)).days
        a,pa=horizons(BODIES[11][1],date,min(30,remaining()));e,pe=horizons(BODIES[3][1],date,min(30,remaining()))
        v=np.array(a[:3])-np.array(e[:3])
        reference.append({"date":date,"newton_position_error_km":float(np.linalg.norm(zero[day,:3]-v)),"solar_1pn_position_error_km":float(np.linalg.norm(modes[1][0][0][day,:3]-v)),"asteroid_only_position_error_km":float(np.linalg.norm(modes[2][0][0][day,:3]-v)),"provenance":[pa,pe]})
    (out/"reference.json").write_text(json.dumps(reference,indent=2,allow_nan=False))
    summary=[{k:v for k,v in r.items() if k!="provenance"} for r in reference]
    np.savetxt(out/"separation.csv",np.column_stack([np.arange(DAYS+1),*series.values()]),delimiter=",",header="day,"+",".join(series),comments="")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(10,5),layout="constrained")
    for name,sep in series.items():ax.plot(np.arange(DAYS+1)/365.25,sep,label=name)
    ax.set(xlabel="Years since 2029-04-01 TDB",ylabel="Position difference from Newton (km)",title="ASTRO-11 | Leading solar 1PN effects")
    ax.grid(alpha=.25);ax.legend();fig.savefig(out/"relativity.png",dpi=200);plt.close(fig)
    theory=analytic_precession()
    gate=passed and control<.1 and max(r["differential_convergence_km"] for r in rows)<.1
    result={"module":"ASTRO-11.1","job_state":"COMPLETED" if gate else "FAILED","verdict":"RESEARCH_ONLY" if gate else "CONTROL_FAILED","physical_validation":False,"claims":[],"memory":{"write":"NOT_STORED"},"source":"JPL_HORIZONS","epoch_tdb":EPOCH,"mercury_analytic_arcsec_century":theory,"mercury":mercury,"independent_dop853":independent,"mercury_gate":passed,"zero_vs_original_max_km":control,"numerical_gate":bool(gate),"cases":rows,"later_JPL_comparison":summary,"elapsed_s":time.monotonic()-start,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"limitations":["Leading solar test-particle 1PN approximation, not full barycentric EIH; no Sun reaction or planet 1PN cross terms, J2 or Yarkovsky.","Isolated Mercury control is not a fit to observations. Later JPL samples are comparison to an external model, not independent observations.","Fixed initial states, no orbital refit or covariance; no impact-risk inference."]}
    (out/"relativity_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
