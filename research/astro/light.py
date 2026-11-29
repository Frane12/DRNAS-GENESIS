"""ASTRO-13: light expanded nominal Apophis model, central symbolic operator audit."""
import csv
import datetime as dt
import json
import hashlib
import math
import sys
import subprocess
import tempfile
import time
from pathlib import Path
import numpy as np
from .solar import BODIES,horizons,events
from .keyhole import EPOCH
from .yarkovsky import track,target,DAYS
from .relativity import analytic_precession
ROOT=Path(__file__).resolve().parents[2]
SOURCE=Path(__file__).with_name("light.cpp")
C=299792458.
FLUX=1361.
A2=-2.9e-14
def var(k):return ["var",k]
def rad(radius,rho,cr):return 3*cr*FLUX/(4*C*rho*radius)
def symbolic_task():
    r=var("R");rho=var("rho");cr=var("Cr");c=var("c");f=var("F")
    p=["div",["mul",["const","3/4"],["mul",cr,f]],["mul",c,["mul",rho,r]]]
    xyz=["vector",var("x"),var("y"),var("z")]
    potential=["div",["mul",["const",-1],var("mu")],["sqrt",["norm2",xyz]]]
    a=["mul",["const",-1],["grad",potential,["x","y","z"]]]
    tide=["jacobian",a,["x","y","z"]]
    return {"variables":{"R":[1,0,0],"rho":[-3,1,0],"Cr":[0,0,0],"c":[1,0,-1],"F":[0,1,-3],"mu":[3,0,-2],"x":[1,0,0],"y":[1,0,0],"z":[1,0,0]},"expressions":[p,a,tide,["trace",tide]],"seeds":[p,xyz],"coordinates":["x","y","z"],"budget":40,"rounds":1}
def symbolic(out,seconds):
    task=symbolic_task()
    p={"schema_version":"1.0","action":"execute","user_message":"Apophis light physics symbolic operators","summary":"Dimension-typed radiation and tidal derivation","assumptions":["Spherical area-to-mass model; exterior Newtonian field."],"task":{"kind":"symbolic_research","task":task}}
    f=out/"symbolic_request.json";f.write_text(json.dumps(p))
    proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(f),"--seconds",str(seconds),"--out",str(out/"symbolic")],cwd=ROOT,check=True,capture_output=True,text=True,timeout=seconds+5)
    receipt=json.loads(proc.stdout)
    r=receipt["symbolic_research"];e=r["expressions"][:4]
    if receipt["job_state"]!="COMPLETED" or r["claims"] or len(e)!=4:raise ValueError("Invalid symbolic receipt")
    if [v["dimension"][:3] for v in e]!=[[1,0,-2],[1,0,-2],[0,0,-2],[0,0,-2]] or [v["shape"] for v in e]!=[[],[3,1],[3,3],[]]:raise ValueError("Symbolic dimensions mismatch")
    (out/"symbolic_receipt.json").write_text(json.dumps(receipt,indent=2))
    return {"generated":r["generated_unique"],"attempts":r["attempts"],"rejected":r["rejected"],"dimensions_pass":True,"operators":[e[0],e[3]],"full_receipt":"symbolic_receipt.json"}
def run(out,seconds=600):
    start=time.monotonic();out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    def left():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("Shared deadline")
        return t
    sym=symbolic(out,min(45,left()*.2))
    states=[];provenance=[]
    for name,code,_ in BODIES:
        s,p=horizons(code,EPOCH,min(30,left()))
        if len(s)!=6 or not all(map(math.isfinite,s)):raise ValueError("Bad JPL state")
        states.append(s);provenance.append({"body":name,**p})
    (out/"initial.json").write_text(json.dumps({"epoch_tdb":EPOCH,"states":states,"provenance":provenance},indent=2))
    # Assumed material values, not measured parameters or an orbit fit.
    cases=[("baseline",3,0.,170.,2200.,0.),("radiation_only",3,0.,170.,2200.,1.3),("thermal_only",7,A2,170.,2200.,0.),("combined",7,A2,170.,2200.,1.3),("low_density",7,A2,170.,1500.,1.3),("high_density",7,A2,170.,3000.,1.3),("radius_low",7,A2,150.,2200.,1.3),("radius_high",7,A2,190.,2200.,1.3),("reflectivity_low",7,A2,170.,2200.,1.),("reflectivity_high",7,A2,170.,2200.,1.8)]
    def cmd(args):return subprocess.run(args,check=True,timeout=left(),capture_output=True,text=True).stdout
    with tempfile.TemporaryDirectory() as td:
        t=Path(td);exe=t/"light";orig=t/"eih";inp=t/"state";tr=t/"track.csv";enc=t/"events.csv"
        for source,binary in ((SOURCE,exe),(SOURCE.with_name("eih.cpp"),orig)):
            cmd(["g++","-std=c++17","-O2","-Wall","-Wextra","-Werror=overflow",str(source),"-o",str(binary)])
        m=[float(cmd([str(exe),"mercury","450",str(k)]).split()[1]) for k in (0,1)]
        if abs(m[1]-m[0]-analytic_precession())>.05:raise ValueError("Mercury control failed")
        inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,states))+"\n")
        def prop(case,fine,original=False):
            name,mask,a2,r,rho,cr=case
            args=[str(orig if original else exe),str(inp),str(DAYS),str(.002 if fine else .02),str(2 if fine else 4),str(tr),str(enc),str(mask),str(a2)]
            if not original:args.append(str(rad(r,rho,cr)))
            cmd(args)
            return track(tr),events(enc)
        original,_=prop(cases[0],True,True)
        data={case[0]:(prop(case,True),prop(case,False)) for case in cases}
    base,be=data["baseline"][0];bc,_=data["baseline"][1]
    zero=float(np.linalg.norm(base[:,:3]-original[:,:3],axis=1).max())
    dates=("2029-04-14","2030-04-01","2033-04-01","2036-04-01","2037-04-01")
    ref={}
    for date in dates:
        a,pa=horizons(BODIES[11][1],date,min(30,left()));e,pe=horizons(BODIES[3][1],date,min(30,left()))
        ref[date]={"day":(dt.date.fromisoformat(date)-dt.date.fromisoformat(EPOCH)).days,"relative":(np.array(a[:3])-np.array(e[:3])).tolist(),"provenance":[pa,pe]}
    (out/"reference.json").write_text(json.dumps(ref,indent=2))
    rows=[];series={};t0=target(be)
    for name,mask,a2,r,rho,cr in cases:
        (f,fe),(co,ce)=data[name]
        delta=f[:,:3]-base[:,:3];sep=np.linalg.norm(delta,axis=1);series[name]=sep
        err=float(np.linalg.norm(delta-(co[:,:3]-bc[:,:3]),axis=1).max())
        per=min(fe,key=lambda e:e["distance_km"])
        errors={d:float(np.linalg.norm(f[q["day"],:3]-q["relative"])) for d,q in ref.items()}
        rows.append({"case":name,"radius_m":r,"density_kg_m3":rho,"Cr":cr,"A2_au_day2":a2,"radiation_1au_m_s2":rad(r,rho,cr),"closest_km":per["distance_km"],"closest_seconds":per["seconds"],"return2036_km":target(fe)["distance_km"],"return2036_delta_km":target(fe)["distance_km"]-t0["distance_km"],"separation_end_km":float(sep[-1]),"peak_separation_km":float(sep.max()),"differential_convergence_km":err,"reference_errors_km":errors})
    gate=zero<.1 and all(r["differential_convergence_km"]<.1 for r in rows)
    np.savetxt(out/"separation.csv",np.column_stack([np.arange(DAYS+1),*series.values()]),delimiter=",",header="day,"+",".join(series),comments="")
    np.savetxt(out/"nominal_relative.csv",np.column_stack([np.arange(DAYS+1),base]),delimiter=",",header="day,x_km,y_km,z_km,vx_km_s,vy_km_s,vz_km_s",comments="")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(11,6),layout="constrained")
    for name in ("radiation_only","thermal_only","combined","low_density","high_density"):ax.plot(np.arange(DAYS+1)/365.25,series[name],label=name)
    ax.set(xlabel="Years since 2029-04-01 TDB",ylabel="Geocentric separation from EIH+J2 baseline (km)",title="DRNAS ASTRO-13 | Expanded physics sensitivity")
    ax.grid(alpha=.25);ax.legend();fig.savefig(out/"expanded_physics.png",dpi=220);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,6),layout="constrained")
    q=base[:31,:3]
    ax.plot(q[:,0]/1e6,q[:,1]/1e6,marker=".",label="Daily nominal samples")
    ax.scatter(0,0,label="Earth",s=30);ax.set_aspect("equal");ax.set(xlabel="ICRF x relative to Earth (million km)",ylabel="ICRF y (million km)",title="Nominal 2029 encounter: XY projection")
    ax.grid(alpha=.25);ax.legend();fig.savefig(out/"encounter.png",dpi=220);plt.close(fig)
    result={"module":"ASTRO-13","job_state":"COMPLETED" if gate else "FAILED","verdict":"RESEARCH_ONLY" if gate else "CONTROL_FAILED","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"symbolic":sym,"mercury_difference_arcsec_century":m[1]-m[0],"baseline_replay_max_km":zero,"numerical_gate":gate,"propagations":21,"cases":rows,"elapsed_s":time.monotonic()-start,"limitations":["Nominal JPL initial state; no impact probability or counterfactual impact search.","Radius, density and reflectivity are assumed; radial pressure spherical, no shadowing, no heat diffusion or shape evolution. A2 fixed empirical scenario, no orbital refit.","Central symbolic operator derivation is separate from C++ hand-coded force; not automatic code generation. Two numerical resolutions; comparison with JPL model not independent observations."]}
    (out/"expanded_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--out",default="runs/expanded");p.add_argument("--seconds",type=float,default=600);a=p.parse_args()
    if not 0<a.seconds<=600:raise ValueError("Invalid deadline")
    result=run(a.out,a.seconds);print(json.dumps(result,indent=2,allow_nan=False));raise SystemExit(result["job_state"]!="COMPLETED")
