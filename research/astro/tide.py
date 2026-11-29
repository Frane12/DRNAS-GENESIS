"""ASTRO-09 tidal forcing and planar rigid-spin sensitivity, research only."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time
import numpy as np
from .solar import BODIES,horizons
from .keyhole import EPOCH
ROOT=Path(__file__).parent
MU=BODIES[3][2]*1e9
G=6.67430e-11
R=170.
RHO=2200.
def tidal(r,radius=R,rho=RHO):
    # largest eigenvalue of the tidal tensor, spherical self-gravity, stress scale
    g=4*math.pi*G*rho*radius/3
    a=2*MU*radius/r**3
    return a,g,a/g,rho*a*radius
def run(task,out,seconds=600):
    if type(task) is not dict or task:raise ValueError("ASTRO-09 accepts empty task")
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic()
    def remaining():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-09 deadline")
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
        tmp=Path(temp);exe=tmp/"orbit";spin=tmp/"spin";inp=tmp/"state";track=tmp/"track.csv";enc=tmp/"enc.csv";path=tmp/"relative"
        for source,target in (("tide_orbit.cpp",exe),("tide.cpp",spin)):
            command(["g++","-std=c++17","-O2","-Wall","-Wextra",str(ROOT/source),"-o",str(target)])
        inp.write_text(f"{len(BODIES)} 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,states))+"\n")
        command([str(exe),str(inp),"16","0.002","0.08333333333333333",str(track),str(enc)])
        data={}
        with track.open() as f:
            for row in csv.DictReader(f):
                i=int(row["index"])
                if i not in (3,11):continue
                t=float(row["seconds"])
                if t<10*86400:continue
                data.setdefault(t,{})[i]=[float(row[k]) for k in ("x","y","z","vx","vy","vz")]
        times=np.array(sorted(data))
        if len(times)!=1729 or not np.allclose(np.diff(times),300,rtol=0,atol=1e-5):raise ValueError("Missing 300 s orbit samples")
        a=np.array([data[t][11] for t in times])-np.array([data[t][3] for t in times])
        if not np.isfinite(a).all():raise ValueError("Nonfinite orbit")
        dist=np.linalg.norm(a[:,:3],axis=1)*1000;i=int(np.argmin(dist))
        x=a[i,:3]/np.linalg.norm(a[i,:3]);z=np.cross(a[i,:3],a[i,3:]);z/=np.linalg.norm(z);y=np.cross(z,x)
        rotated=a[:,:3]@np.stack([x,y,z],axis=1)*1000
        np.savetxt(path,np.column_stack([times,rotated]),fmt="%.17g")
        def rotate(n):
            return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(io.StringIO(command([str(spin),str(path),str(n)])))]
        coarse,fine=rotate(2),rotate(4)
        if len(coarse)!=144 or len(fine)!=144:raise ValueError("Missing spin samples")
    if any(not math.isfinite(v) for row in coarse+fine for v in row.values()):raise ValueError("Nonfinite spin result")
    err=max(abs(a["final_omega_rad_s"]-b["final_omega_rad_s"]) for a,b in zip(coarse,fine))
    sphere=max(abs(r["delta_omega_rad_s"]) for r in fine if r["axis_ratio"]==1)
    acc,g,rel,stress=tidal(float(dist[i]))
    # Exact radial acceleration difference at near surface; independent linearization check.
    d=float(dist[i]);exact=MU/(d-R)**2-MU/d**2
    linerr=abs(exact-acc)/acc
    summary=[]
    for ratio in (1.,1.3,1.7):
        for sign in (-1,1):
            rows=[r for r in fine if r["axis_ratio"]==ratio and r["spin_sign"]==sign]
            periods=[r["final_period_h"] for r in rows]
            summary.append({"axis_ratio":ratio,"spin_sign":sign,"min_period_h":min(periods),"max_period_h":max(periods),"median_period_h":float(np.median(periods)),"spin_reversals":sum(r["final_omega_rad_s"]*sign<0 for r in rows)})
    with (out/"spin.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(fine[0]));w.writeheader();w.writerows(fine)
    t=(times-times[i])/3600
    vals=np.array([tidal(float(d)) for d in dist])
    np.savetxt(out/"tidal.csv",np.column_stack([t,dist/1000,vals]),delimiter=",",header="hours_from_sampled_perigee,distance_km,tidal_m_s2,self_g_m_s2,ratio,stress_scale_pa",comments="")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(10,5),layout="constrained")
    ax.plot(t,vals[:,2]*100)
    ax.set(xlim=(-12,12),xlabel="Hours from sampled perigee",ylabel="Peak radial tide / spherical self-gravity (%)",title="ASTRO-09 | Earth tidal loading")
    ax.grid(alpha=.25);fig.savefig(out/"tides.png",dpi=200);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,5),layout="constrained")
    for ratio in (1.3,1.7):
        for sign in (-1,1):
            rr=[r for r in fine if r["axis_ratio"]==ratio and r["spin_sign"]==sign]
            ax.plot([r["phase_deg"] for r in rr],[r["final_period_h"] for r in rr],marker=".",label=f"a/b={ratio}, spin={sign:+d}")
    ax.axhline(25,linestyle=":",color="gray",label="Initial period")
    ax.set(xlabel="Initial phase (deg)",ylabel="Final planar period (h)",title="Idealized ellipsoid spin sensitivity")
    ax.grid(alpha=.25);ax.legend();fig.savefig(out/"spin.png",dpi=200);plt.close(fig)
    result={"module":"ASTRO-09","job_state":"COMPLETED","verdict":"RESEARCH_ONLY","physical_validation":False,"claims":[],"memory":{"write":"NOT_STORED"},"source":"JPL_HORIZONS","radius_m_assumed":R,"density_kg_m3_assumed":RHO,"sampled_perigee_km":float(dist[i]/1000),"sampled_perigee_seconds":float(times[i]),"peak_radial_tide_m_s2":acc,"spherical_self_gravity_m_s2":g,"tide_gravity_ratio":rel,"stress_scale_pa_not_FEM":stress,"linearization_relative_error":linerr,"spin_cases":len(fine),"spin_summary":summary,"rotation_step_convergence_rad_s":err,"sphere_zero_torque_residual_rad_s":sphere,"numerical_gate":bool(err<1e-8 and sphere<1e-14 and linerr<1e-4),"elapsed_s":time.monotonic()-start,"source_sha256":{n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in ("tide.cpp","tide_orbit.cpp")},"limitations":["Planar rigid ellipsoid, assumed 25 h principal-axis period; actual Apophis tumbles in 3D. No real spin-state prediction.","Spherical gravity and stress dimensional scale, not an elastic/DEM model or prediction of cracks, landslides or seismicity.","Earth torque only; orbit sampled every 300 s, interpolated linearly for both rotational timesteps. No independent physical validation."]}
    (out/"tide_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
