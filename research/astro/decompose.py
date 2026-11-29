"""ASTRO-16: distinguish empirical radial corrections from lightweight thermal response."""
import argparse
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
from .solar import BODIES,horizons
from .yarkovsky import track,DAYS
from .relativity import analytic_precession
from .reconstruct import STATE_SCALE,A2_SCALE,RAD_SCALE,STATE_BOUND,A2_BOUND,RAD_BOUND
SOURCE=Path(__file__).with_name("decompose.cpp")
ROOT=Path(__file__).resolve().parents[2]
EPOCH="2029-04-01"
# Previous dates may inform training; final test dates not used in ASTRO-11..15.
TRAIN=("2029-04-03","2029-04-10","2029-04-15","2029-05-15","2030-07-01","2032-07-01","2034-07-01","2036-07-01")
TEST=("2029-04-08","2029-04-19","2029-11-15","2030-11-15","2032-11-15","2034-11-15","2036-11-15","2037-03-01")
EPS=.9;SIGMA=5.670374419e-8;FLUX=1361.;ALBEDO=.2
T1=((1-ALBEDO)*FLUX/(EPS*SIGMA))**.25
def theta(gamma,period):
    return gamma*math.sqrt(2*math.pi/(3600*period))/(EPS*SIGMA*T1**3)
def rmse(a,b):return float(np.sqrt(np.mean(np.sum((a-b).reshape(-1,3)**2,axis=1))))
def day(d):return (dt.date.fromisoformat(d)-dt.date.fromisoformat(EPOCH)).days
def symbolic_check(out,seconds):
    v=lambda k:["var",k]
    u=["div",v("AU"),v("r")]
    terms=[["mul",v(k),["pow",u,p]] for k,p in (("A",2),("B",3),("C",4))]
    mixed=["add",["add",terms[0],terms[1]],terms[2]]
    # Theta = thermal inertia * sqrt(omega) / (epsilon*sigma*T^3).
    # Use sqrt(omega) as its own dimensioned variable (T^-1/2 is not in integer grammar).
    # Instead verify Theta^2 with integer SI dimensions.
    thermal2=["div",["mul",["pow",v("G"),2],v("w")],["pow",["mul",v("eps"),["mul",v("sigma"),["pow",v("T"),3]]],2]]
    expressions=terms+[mixed,thermal2]
    task={"variables":{"AU":[1,0,0],"r":[1,0,0],"A":[1,0,-2],"B":[1,0,-2],"C":[1,0,-2],"G":[0,1,-0,0,-1,0,0],"w":[0,0,-1],"eps":[0,0,0],"sigma":[0,1,-3,0,-4,0,0],"T":[0,0,0,0,1,0,0]},"expressions":terms+[mixed],"seeds":terms,"budget":50,"rounds":1}
    # Thermal inertia itself has half-integer time exponent. Represent its square directly.
    task["variables"].pop("G");task["variables"]["G2"]=[0,2,-5,0,-2,0,0]
    thermal2[1][1]=v("G2")
    task["expressions"].append(thermal2)
    req={"schema_version":"1.0","action":"execute","user_message":"ASTRO-16 mixed force and thermal dimensions","summary":"Check mixed radial accelerations and squared thermal parameter","assumptions":["Positive radius and temperature; integer SI powers; phenomenological response."],"task":{"kind":"symbolic_research","task":task}}
    f=out/"symbolic_request.json";f.write_text(json.dumps(req))
    p=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(f),"--seconds",str(seconds),"--out",str(out/"symbolic")],cwd=ROOT,check=True,capture_output=True,text=True,timeout=seconds+5)
    r=json.loads(p.stdout);sr=r["symbolic_research"]
    if r["job_state"]!="COMPLETED" or sr["claims"] or len(sr["expressions"])<5:raise ValueError("Symbolic gate")
    es=sr["expressions"][:5]
    if [e["dimension"][:3] for e in es]!=[[1,0,-2]]*4+[[0,0,0]] or any(es[-1]["dimension"]):raise ValueError("Symbolic dimensions")
    (out/"symbolic_receipt.json").write_text(json.dumps(r,indent=2))
    return {"attempts":sr["attempts"],"generated":sr["generated_unique"],"rejected":sr["rejected"],"dimensional_gate":True,"expressions":[e["expression"] for e in es]}
def run(out,frozen,seconds=600):
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic();out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    def left():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-16 deadline")
        return t
    sym=symbolic_check(out,min(45,left()*.15))
    old=Path(frozen);initial=json.loads((old/"initial.json").read_text());selection=json.loads((old/"selection.json").read_text())
    winner14=selection["winner"]
    if initial["epoch_tdb"]!=EPOCH or winner14["radial_power"]!=3 or winner14["transverse_power"]!=2:raise ValueError("Unexpected ASTRO-14 artifact")
    states=initial["states"]
    if len(states)!=12 or any(len(s)!=6 or not all(map(math.isfinite,s)) for s in states):raise ValueError("Invalid frozen states")
    def reference(dates):
        result={}
        for d in dates:
            a,pa=horizons(BODIES[11][1],d,min(30,left()));e,pe=horizons(BODIES[3][1],d,min(30,left()))
            result[d]={"relative":(np.array(a)-np.array(e))[:3].tolist(),"provenance":[pa,pe]}
        return result
    def vec(a,dates):return np.concatenate([a[day(d),:3] for d in dates])
    def refvec(r):return np.concatenate([v["relative"] for v in r.values()])
    training=reference(TRAIN);y=refvec(training)
    (out/"training.json").write_text(json.dumps(training,indent=2))
    count=0
    def command(a):return subprocess.run(a,check=True,timeout=left(),capture_output=True,text=True).stdout
    with tempfile.TemporaryDirectory() as td:
        t=Path(td);exe=t/"decompose";inp=t/"state";tr=t/"track.csv";enc=t/"events.csv"
        command(["g++","-std=c++17","-O2","-Wall","-Wextra","-Werror=overflow",str(SOURCE),"-o",str(exe)])
        m=[float(command([str(exe),"mercury","450",str(k)]).split()[1]) for k in (0,1)]
        if abs(m[1]-m[0]-analytic_precession())>.05 or abs(m[0])>.01:raise ValueError("Mercury gate")
        def prop(p,th=0.,fine=True):
            nonlocal count
            p=np.asarray(p,dtype=float)
            if p.shape!=(10,) or not np.isfinite(p).all() or np.max(np.abs(p[:6]))>STATE_BOUND+1e-7 or abs(p[6])>A2_BOUND+1e-7 or not 0<=p[7]<=RAD_BOUND+1e-7 or np.max(np.abs(p[8:]))>RAD_BOUND+1e-7:raise ValueError("Invalid parameters")
            st=[s.copy() for s in states];st[-1]=(np.array(st[-1])+p[:6]*STATE_SCALE).tolist()
            inp.write_text("12 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,st))+"\n")
            command([str(exe),str(inp),str(DAYS),str(.0005 if fine else .002),str(1 if fine else 2),str(tr),str(enc),"7",str(p[6]*A2_SCALE),str(p[7]*RAD_SCALE),str(p[8]*RAD_SCALE),str(p[9]*RAD_SCALE),str(th)])
            count+=1;return track(tr)
        z=np.zeros(10);base=prop(z);b=vec(base,TRAIN)
        columns={}
        for k in list(range(6))+[7,8,9]:
            q=z.copy();q[k]=1
            plus=vec(prop(q),TRAIN)
            columns[k]=plus-b if k==7 else (plus-vec(prop(-q),TRAIN))/2
        # Thermal response uses a spherical, diurnally averaged heuristic:
        # W(Theta)=Theta/(1+Theta+Theta^2/2), Theta(r)=Theta1*(r/AU)^1.5.
        # Gamma, period are hypotheses, not measured Apophis inputs. Gamma/sqrt(P) degeneracy.
        thermal_cases=[(0.,None,None)]+[(theta(g,p),g,p) for g in (100.,300.,600.) for p in (15.,30.)]
        candidates=[];lo=np.array([-STATE_BOUND]*6+[-A2_BOUND,0.,-RAD_BOUND,-RAD_BOUND]);hi=np.array([STATE_BOUND]*6+[A2_BOUND,RAD_BOUND,RAD_BOUND,RAD_BOUND])
        for th,g,p in thermal_cases:
            q=z.copy();q[6]=1
            c=(vec(prop(q,th),TRAIN)-vec(prop(-q,th),TRAIN))/2
            X=np.column_stack([columns[k] if k!=6 else c for k in range(10)])
            for family,active in (("physical_r2",list(range(8))),("r2_plus_r3",list(range(9))),("r2_plus_r3_r4",list(range(10)))):
                # Fit with the same six state corrections and bounded force coefficients.
                mat=X[:,active];fit=lsq_linear(mat,y-b,bounds=(lo[active],hi[active]),tol=1e-10,max_iter=200)
                if not fit.success:continue
                v=z.copy();v[active]=fit.x
                a=prop(v,th);sv=np.linalg.svd(mat,compute_uv=False)
                norms=np.linalg.norm(mat,axis=0)
                normed=mat/np.maximum(norms,1e-30)
                ns=np.linalg.svd(normed,compute_uv=False)
                row={"family":family,"theta1":th,"gamma_assumed":g,"period_h_assumed":p,"parameters":v.tolist(),"train_rmse_km":rmse(vec(a,TRAIN),y),"linearized_train_rmse_km":rmse(b+X@v,y),"design_condition_scaled":float(sv[0]/max(sv[-1],1e-30)),"design_condition_unit_columns":float(ns[0]/max(ns[-1],1e-30)),"radial_column_cosines":{"r2_r3":float(np.dot(columns[7],columns[8])/(np.linalg.norm(columns[7])*np.linalg.norm(columns[8]))),"r3_r4":float(np.dot(columns[8],columns[9])/(np.linalg.norm(columns[8])*np.linalg.norm(columns[9])))},"active_bounds":sum(bool(abs(fit.x[i]-lo[k])<1e-6 or abs(fit.x[i]-hi[k])<1e-6) for i,k in enumerate(active))}
                candidates.append(row)
        if not candidates:raise ValueError("No converged fit")
        physical=min((r for r in candidates if r["family"]=="physical_r2"),key=lambda r:r["train_rmse_km"])
        standard=min((r for r in candidates if r["family"]=="physical_r2" and r["theta1"]==0),key=lambda r:r["train_rmse_km"])
        selected=min(candidates,key=lambda r:r["train_rmse_km"])
        frozen14=z.copy();frozen14[:7]=winner14["parameters"][:7];frozen14[8]=winner14["parameters"][7]
        frozen_row={"family":"frozen_ASTRO14","parameters":frozen14.tolist(),"theta1":0.}
        base_row={"family":"baseline","parameters":z.tolist(),"theta1":0.}
        models={"baseline":base_row,"frozen_ASTRO14":frozen_row,"standard_r2":standard,"thermal_r2":physical,"selected":selected}
        (out/"selection.json").write_text(json.dumps({"candidates":candidates,"selected":selected,"best_physical":physical,"standard":standard},indent=2,allow_nan=False))
        paths={name:(prop(r["parameters"],r["theta1"]),prop(r["parameters"],r["theta1"],False)) for name,r in models.items()}
    # Test fetched after freezing all selections. No retuning on these dates.
    test=reference(TEST);yy=refvec(test);(out/"holdout.json").write_text(json.dumps(test,indent=2))
    rows=[]
    for name,(f,c) in paths.items():
        err={d:float(np.linalg.norm(f[day(d),:3]-np.array(test[d]["relative"]))) for d in TEST}
        conv=float(np.linalg.norm(f[:,:3]-c[:,:3],axis=1).max())
        testconv=float(np.linalg.norm((vec(f,TEST)-vec(c,TEST)).reshape(-1,3),axis=1).max())
        rows.append({"model":name,"family":models[name]["family"],"theta1":models[name]["theta1"],"train_rmse_km":rmse(vec(f,TRAIN),y),"holdout_rmse_km":rmse(vec(f,TEST),yy),"holdout_errors_km":err,"max_daily_convergence_km":conv,"max_test_convergence_km":testconv})
    gate=all(r["max_daily_convergence_km"]<1 for r in rows)
    by={r["model"]:r for r in rows}
    gap=by["thermal_r2"]["holdout_rmse_km"]-by["selected"]["holdout_rmse_km"]
    margin=by["thermal_r2"]["max_test_convergence_km"]+by["selected"]["max_test_convergence_km"]
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(11,5.5),layout="constrained")
    for r in rows:ax.semilogy(TEST,[max(r["holdout_errors_km"][d],1e-9) for d in TEST],marker="o",label=r["model"])
    ax.set(ylabel="JPL relative position residual (km)",title="ASTRO-16 | Frozen held-out model comparison");ax.tick_params(axis="x",rotation=25);ax.grid(alpha=.25);ax.legend();fig.savefig(out/"holdout.png",dpi=220);plt.close(fig)
    result={"module":"ASTRO-16","job_state":"COMPLETED" if gate else "FAILED","verdict":"RESEARCH_ONLY" if gate else "CONTROL_FAILED","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"symbolic":sym,"mercury_arcsec_century":m[1]-m[0],"candidate_count":len(candidates),"propagations":count,"train_dates":TRAIN,"holdout_dates":TEST,"selected":selected,"best_physical":physical,"standard_r2":standard,"results":rows,"empirical_advantage_resolved_at_tested_resolution":gap>margin,"empirical_advantage_km":gap,"comparison_margin_km":margin,"numerical_gate":gate,"thermal_T1_K_assumed":T1,"elapsed_s":time.monotonic()-start,"source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"limitations":["Empirical signed r^-3/r^-4 corrections are not radiation laws. Fits use JPL model states, not original observations or covariance.","Thermal response is a simplified quasi-equilibrium heuristic with fixed albedo/emissivity, no shape model, obliquity, heat PDE, spin evolution or observed material parameters. Gamma/sqrt(period) is degenerate by construction; amplitude fitted independently.","Candidate families and thermal grid bounded; condition numbers diagnose local parameter degeneracy, not physical identification. Comparison margin is a numerical diagnostic, not rigorous error bound. No independent NHC certificate or risk inference."]}
    (out/"decomposition_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",default="runs/decomposition");p.add_argument("--frozen",required=True);p.add_argument("--seconds",type=float,default=600);a=p.parse_args()
    r=run(a.out,a.frozen,a.seconds);print(json.dumps(r,indent=2,allow_nan=False));raise SystemExit(not r["numerical_gate"])
