"""ASTRO-08: finite-time sensitivity of the nominal Apophis orbit, not proof of chaos."""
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
from .solar import BODIES, SOURCE, horizons
from .keyhole import EPOCH

DAYS=2922
TAU=86400.0 # scaled state (r, TAU*v) in km

def load_relative(path,days):
    a=np.full((days+1,2,6),np.nan)
    with path.open() as f:
        for row in csv.DictReader(f):
            i=int(row["index"])
            if i not in (3,11):continue
            t=float(row["seconds"]);j=round(t/86400)
            if not 0<=j<=days or abs(t-j*86400)>1e-5:raise ValueError("Unexpected sample time")
            a[j,0 if i==3 else 1]=[float(row[k]) for k in ("x","y","z","vx","vy","vz")]
    if not np.isfinite(a).all():raise ValueError("Missing or nonfinite daily states")
    a=a[:,1]-a[:,0];a[:,3:]*=TAU
    return a

def metrics(m):
    s=np.linalg.svd(m,compute_uv=False)
    return s[:,0],s[:,-1],np.linalg.det(m)

def run(task,out,seconds=600):
    if type(task) is not dict or task:raise ValueError("ASTRO-08 accepts empty task only")
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic()
    def remaining():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-08 deadline")
        return t
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    states=[];provenance=[]
    for name,code,_ in BODIES:
        s,p=horizons(code,EPOCH,min(30,remaining()))
        if len(s)!=6 or not all(map(math.isfinite,s)):raise ValueError("Invalid JPL state")
        states.append(s);provenance.append({"body":name,**p})
    (out/"initial.json").write_text(json.dumps({"epoch_tdb":EPOCH,"states":states,"provenance":provenance},indent=2))
    with tempfile.TemporaryDirectory() as temp:
        tmp=Path(temp);exe=tmp/"solar";inp=tmp/"state";track=tmp/"track.csv";enc=tmp/"events.csv"
        subprocess.run(["g++","-std=c++17","-O2","-Wall","-Wextra",str(SOURCE),"-o",str(exe)],check=True,timeout=remaining(),capture_output=True)
        def integrate(axis,delta,tol,cap):
            st=[s.copy() for s in states]
            if axis is not None:st[11][axis]+=delta/(TAU if axis>=3 else 1)
            inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,st))+"\n")
            subprocess.run([str(exe),str(inp),str(DAYS),str(tol),str(cap),str(track),str(enc)],check=True,timeout=remaining(),capture_output=True)
            return load_relative(track,DAYS)
        def jac(eps,tol,cap):
            m=np.empty((DAYS+1,6,6))
            for axis in range(6):
                plus=integrate(axis,eps,tol,cap);minus=integrate(axis,-eps,tol,cap)
                m[:,:,axis]=(plus-minus)/(2*eps)
            return m
        a=jac(1.,.02,4)
        b=jac(1.,.002,2)
        c=jac(.25,.002,2)
        nominal=integrate(None,0,.002,2)
    gains,small,det=metrics(b);ga,_,_=metrics(a);gc,_,_=metrics(c)
    if not all(np.isfinite(x).all() for x in (gains,small,det,ga,gc)):raise ValueError("Nonfinite sensitivity")
    # Norm-wise matrix convergence, not just maximum singular-value convergence.
    scale=np.maximum(np.linalg.norm(b,axis=(1,2)),1)
    integration=np.linalg.norm(a-b,axis=(1,2))/scale
    amplitude=np.linalg.norm(c-b,axis=(1,2))/scale
    gain_int=np.abs(ga-gains)/np.maximum(gains,1)
    gain_amp=np.abs(gc-gains)/np.maximum(gains,1)
    initial_residual=float(np.linalg.norm(b[0]-np.eye(6)))
    if initial_residual>1e-5:raise ValueError("Initial Jacobian is not identity")
    t=np.arange(DAYS+1,dtype=float)
    ftle=np.zeros(DAYS+1);ftle[1:]=np.log(gains[1:])/(t[1:]/365.25)
    dist=np.linalg.norm(nominal[:,:3],axis=1)
    with (out/"sensitivity.csv").open("w") as f:
        w=csv.writer(f);w.writerow(["day","earth_distance_km","sigma_max","sigma_min","finite_time_exponent_per_year","determinant_fd","integration_matrix_relative","amplitude_matrix_relative","integration_gain_relative","amplitude_gain_relative"])
        for i in range(DAYS+1):w.writerow([i,dist[i],gains[i],small[i],ftle[i] if i else "",det[i],integration[i],amplitude[i],gain_int[i],gain_amp[i]])
    np.savez_compressed(out/"jacobian.npz",coarse=a,fine=b,small_perturbation=c)
    def sample(i):
        return {"day":int(i),"date_tdb":str(dt.date.fromisoformat(EPOCH)+dt.timedelta(days=int(i))),"earth_distance_km":float(dist[i]),"sigma_max":float(gains[i]),"finite_time_exponent_per_year":float(ftle[i]) if i else None,"integration_matrix_relative":float(integration[i]),"amplitude_matrix_relative":float(amplitude[i]),"determinant_fd":float(det[i])}
    checkpoints=[sample(i) for i in (0,10,12,13,14,20,30,365,1461,2557,DAYS)]
    peak=sample(np.argmax(gains))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(11,5.5),layout="constrained")
    ax.semilogy(t/365.25,gains,label="Maximum singular value")
    ax.semilogy(t/365.25,gc,"--",label="Quarter perturbation")
    ax.axvline(12/365.25,color="gray",linestyle=":",label="2029 flyby")
    ax.set(xlabel="Years since 2029-04-01 TDB",ylabel="Scaled state amplification",title="ASTRO-08 | Finite-time orbital sensitivity")
    ax.grid(alpha=.25);ax.legend();fig.savefig(out/"sensitivity.png",dpi=200);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,5),layout="constrained")
    ax.semilogy(t[:61],gains[:61],label="Maximum singular value")
    ax.axvline(12,color="gray",linestyle=":",label="Flyby date")
    ax.set(xlabel="Days since 2029-04-01 TDB",ylabel="Scaled state amplification",title="First 60 days: Earth encounter")
    ax.grid(alpha=.25);ax.legend();fig.savefig(out/"flyby_zoom.png",dpi=200);plt.close(fig)
    result={"module":"ASTRO-08","job_state":"COMPLETED","verdict":"RESEARCH_ONLY","physical_validation":False,"claims":[],"memory":{"write":"NOT_STORED"},"source":"JPL_HORIZONS","epoch_tdb":EPOCH,"days":DAYS,"state_metric":"(r in km, 86400 s * v in km/s)","propagations":37,"initial_identity_residual":initial_residual,"max_integration_matrix_relative":float(integration.max()),"max_amplitude_matrix_relative":float(amplitude.max()),"max_integration_gain_relative":float(gain_int.max()),"max_amplitude_gain_relative":float(gain_amp.max()),"numerical_gate":bool(integration.max()<.01 and amplitude.max()<.01),"checkpoints":checkpoints,"peak":peak,"elapsed_s":time.monotonic()-start,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"limitations":["Central finite-difference Jacobian, not an exact variational solution; fixed planetary initial states, perturb asteroid only.","Finite-time exponent depends on time horizon and scaling; positive value is not proof of asymptotic chaos. Determinant is diagnostic only and may be ill-conditioned.","Newtonian model lacks PPN, J2, Yarkovsky and covariance; no independently validated prediction. Daily sampling misses subdaily peaks."]}
    (out/"chaos_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
