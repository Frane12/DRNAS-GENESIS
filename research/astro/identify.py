"""ASTRO-17: local identifiability, nuisance projection, experimental design."""
import argparse
import datetime as dt
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time
import numpy as np
from scipy.optimize import lsq_linear
from .solar import BODIES,horizons
from .yarkovsky import track,DAYS
from .relativity import analytic_precession
from .decompose import symbolic_check
from .reconstruct import STATE_SCALE,A2_SCALE,RAD_SCALE,STATE_BOUND,A2_BOUND,RAD_BOUND
SOURCE=Path(__file__).with_name("decompose.cpp")
EPOCH=dt.date(2029,4,1)
NAMES=["dx","dy","dz","dvx","dvy","dvz","A2","R2","R3","R4"]
# Illustrative equal Cartesian precision, not a real measurement covariance.
SIGMA=np.array([1.,1.,1.,1e-6,1e-6,1e-6])
TEST=("2029-04-09","2029-04-22","2030-02-15","2031-02-15","2033-02-15","2035-02-15","2036-02-15","2037-01-15")
def date(i):return (EPOCH+dt.timedelta(days=int(i))).isoformat()
def index(d):return (dt.date.fromisoformat(d)-EPOCH).days
def flatten(J,days,velocity):
    n=6 if velocity else 3
    return (J[days,:n,:]/SIGMA[:n,None]).reshape(-1,10)
def project(X):
    # Six initial-state coordinates and the transverse A2 are nuisance parameters.
    N,F=X[:,:7],X[:,7:]
    U,s,V=np.linalg.svd(N,full_matrices=False)
    rank=int(np.sum(s>max(s[0]*1e-10,1e-12)))
    Q=U[:,:rank]
    return F-Q@(Q.T@F),rank
def metrics(J,K,days,velocity):
    X=flatten(J,days,velocity);Y=flatten(K,days,velocity)
    F,rank=project(X);G,_=project(Y)
    U,s,V=np.linalg.svd(F,full_matrices=False)
    noise=float(np.linalg.norm(F-G,2))
    return {"nuisance_rank":rank,"radial_singular_values":s.tolist(),"radial_condition":float(s[0]/max(s[-1],1e-30)),"projected_difference_norm":noise,"modes_above_10x_difference":int(np.sum(s>10*noise)),"weakest_radial_combination":dict(zip(NAMES[7:],V[-1].tolist())),"strongest_radial_combination":dict(zip(NAMES[7:],V[0].tolist())),"orthogonality_residual":float(np.linalg.norm(V@V.T-np.eye(3)))}
def select_days(J,candidates,n,velocity):
    # Greedy regularized Schur-complement D-optimality: nuisance parameters marginalized.
    # Ridge is a design regularizer, not a measured prior.
    rows=6 if velocity else 3
    X=J[candidates,:rows,:]/SIGMA[:rows,None]
    gram=np.einsum("dri,drj->dij",X,X)
    ridge=1e-8*np.eye(10);M=ridge.copy();used=[]
    for _ in range(n):
        best=None
        for k,g in enumerate(gram):
            if k in used:continue
            A=M+g
            # log det of full information minus log det of nuisance block.
            score=np.linalg.slogdet(A)[1]-np.linalg.slogdet(A[:7,:7])[1]
            if best is None or score>best[0]:best=(score,k)
        k=best[1];used.append(k);M+=gram[k]
    return sorted(candidates[k] for k in used)
def run(out,frozen,seconds=600):
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    start=time.monotonic();out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    def left():
        t=seconds-(time.monotonic()-start)
        if t<=0:raise TimeoutError("ASTRO-17 deadline")
        return t
    sym=symbolic_check(out,min(35,left()*.15))
    raw=json.loads((Path(frozen)/"initial.json").read_text())
    if raw["epoch_tdb"]!=EPOCH.isoformat():raise ValueError("Wrong initial epoch")
    states=raw["states"]
    if len(states)!=12 or any(len(s)!=6 or not all(map(math.isfinite,s)) for s in states):raise ValueError("Invalid initial states")
    count=0;z=np.zeros(10)
    def cmd(a):return subprocess.run(a,check=True,timeout=left(),capture_output=True,text=True).stdout
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td);exe=tmp/"identify";inp=tmp/"state";tr=tmp/"track.csv";enc=tmp/"events.csv"
        cmd(["g++","-std=c++17","-O2","-Wall","-Wextra","-Werror=overflow",str(SOURCE),"-o",str(exe)])
        m=[float(cmd([str(exe),"mercury","450",str(k)]).split()[1]) for k in (0,1)]
        if abs(m[1]-m[0]-analytic_precession())>.05 or abs(m[0])>.01:raise ValueError("Mercury control")
        def prop(p,fine=True):
            nonlocal count
            p=np.array(p,dtype=float)
            if p.shape!=(10,) or not np.isfinite(p).all() or np.max(np.abs(p[:6]))>STATE_BOUND+1e-7 or abs(p[6])>A2_BOUND+1e-7 or not 0<=p[7]<=RAD_BOUND+1e-7 or np.max(np.abs(p[8:]))>RAD_BOUND+1e-7:raise ValueError("Parameter bounds")
            st=[s.copy() for s in states];st[-1]=(np.array(st[-1])+p[:6]*STATE_SCALE).tolist()
            inp.write_text("12 3 11\n"+"\n".join(" ".join(map(str,[b[2],*s])) for b,s in zip(BODIES,st))+"\n")
            cmd([str(exe),str(inp),str(DAYS),str(.0005 if fine else .002),str(1 if fine else 2),str(tr),str(enc),"7",str(p[6]*A2_SCALE),str(p[7]*RAD_SCALE),str(p[8]*RAD_SCALE),str(p[9]*RAD_SCALE),"0"])
            count+=1;return track(tr)
        # One-sided derivative for nonnegative R2, centered for other terms.
        # Different step AND integration resolution to probe sensitivity reproducibility.
        def jac(h,fine):
            base=prop(z,fine);cols=[]
            for k in range(10):
                q=z.copy();q[k]=h;plus=prop(q,fine)
                if k==7:cols.append((plus-base)/h)
                else:cols.append((plus-prop(-q,fine))/(2*h))
            return base,np.stack(cols,axis=-1)
        base,J=jac(1.,True);coarse,K=jac(2.,False)
        if not np.isfinite(J).all() or not np.isfinite(K).all():raise ValueError("Nonfinite Jacobian")
        pool=sorted(set(range(2,DAYS,21))|set(range(3,22))|{DAYS-2})
        pool=[i for i in pool if date(i) not in TEST]
        n=12
        uniform=[pool[int(i)] for i in np.linspace(0,len(pool)-1,n)]
        optpos=select_days(J,pool,n,False);optboth=select_days(J,pool,n,True)
        designs={"uniform_position":(uniform,False),"optimized_position":(optpos,False),"optimized_position_velocity":(optboth,True)}
        design_results={k:{"dates":[date(i) for i in d],"uses_velocity":v,**metrics(J,K,d,v)} for k,(d,v) in designs.items()}
        (out/"designs_frozen.json").write_text(json.dumps(design_results,indent=2,allow_nan=False))
        # Synthetic recovery test: known local force perturbations and state, not a measurement.
        truth=np.array([.5,-.5,.25,.1,-.15,.2,-1.5,1.,-.5,.25])
        truth_path=prop(truth)
        cache={};provenance=[]
        def ref(d):
            if d not in cache:
                a,pa=horizons(BODIES[11][1],d,min(30,left()));e,pe=horizons(BODIES[3][1],d,min(30,left()))
                cache[d]=np.array(a)-np.array(e);provenance.append({"date":d,"provenance":[pa,pe]})
            return cache[d]
        lo=np.array([-STATE_BOUND]*6+[-A2_BOUND,0.,-RAD_BOUND,-RAD_BOUND])
        hi=np.array([STATE_BOUND]*6+[A2_BOUND,RAD_BOUND,RAD_BOUND,RAD_BOUND])
        fitted={};synthetic={}
        for label,(days,v) in designs.items():
            nobs=6 if v else 3
            X=flatten(J,days,v)
            y=(np.array([ref(date(i)) for i in days])[:,:nobs]-base[days,:nobs])/SIGMA[:nobs]
            ys=(truth_path[days,:nobs]-base[days,:nobs])/SIGMA[:nobs]
            fit=lsq_linear(X,ys.ravel(),bounds=(lo,hi),tol=1e-10,max_iter=200)
            if not fit.success:raise ValueError("Synthetic fit failed")
            synthetic[label]={"known_parameters":truth.tolist(),"recovered_parameters":fit.x.tolist(),"parameter_error_l2":float(np.linalg.norm(fit.x-truth)),"radial_parameter_error_l2":float(np.linalg.norm(fit.x[7:]-truth[7:]))}
            # Fixed nested model families; no choice based on held-out data.
            for family,active in (("state_A2",list(range(7))),("state_A2_R2",list(range(8))),("full",list(range(10)))):
                res=lsq_linear(X[:,active],y.ravel(),bounds=(lo[active],hi[active]),tol=1e-10,max_iter=200)
                if not res.success:raise ValueError("Fit failed")
                p=z.copy();p[active]=res.x
                a=prop(p);c=prop(p,False)
                fitted[label+"/"+family]=(p,a,c)
        (out/"fits_frozen.json").write_text(json.dumps({k:v[0].tolist() for k,v in fitted.items()},indent=2))
        hold=np.array([ref(d) for d in TEST]);ii=[index(d) for d in TEST]
        def score(a):return float(np.sqrt(np.mean(np.sum((a[ii,:3]-hold[:,:3])**2,axis=1))))
        fits=[{"model":k,"holdout_position_rmse_km":score(a),"max_daily_position_convergence_km":float(np.linalg.norm(a[:,:3]-c[:,:3],axis=1).max()),"parameters":p.tolist()} for k,(p,a,c) in fitted.items()]
    (out/"reference_provenance.json").write_text(json.dumps(provenance,indent=2,allow_nan=False))
    np.savez_compressed(out/"sensitivity.npz",fine=J,comparison=K,base=base,parameter_names=NAMES)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(9,5),layout="constrained")
    for name,r in design_results.items():ax.semilogy([1,2,3],np.maximum(r["radial_singular_values"],1e-30),marker="o",label=name)
    ax.set(xticks=[1,2,3],xlabel="Projected radial singular mode",ylabel="Weighted singular value",title="ASTRO-17 | Information after nuisance projection");ax.grid(alpha=.25);ax.legend();fig.savefig(out/"singular_modes.png",dpi=220);plt.close(fig)
    gate=all(r["max_daily_position_convergence_km"]<1 for r in fits) and all(r["orthogonality_residual"]<1e-10 for r in design_results.values())
    result={"module":"ASTRO-17","job_state":"COMPLETED" if gate else "FAILED","verdict":"RESEARCH_ONLY" if gate else "CONTROL_FAILED","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"symbolic":sym,"mercury_arcsec_century":m[1]-m[0],"propagations":count,"design_pool_size":len(pool),"sample_count":n,"assumed_sigma_position_km":1.,"assumed_sigma_velocity_km_s":1e-6,"designs":design_results,"synthetic_recovery":synthetic,"holdout_dates":TEST,"baseline_holdout_rmse_km":score(base),"fits":fits,"numerical_gate":gate,"elapsed_s":time.monotonic()-start,"limitations":["Local finite-difference sensitivity in a bounded empirical model, not global identifiability. Singular values depend on parameter scales and assumed observation weights; comparison across velocity and position designs is hypothetical.","Cartesian JPL states are correlated model output, not independent measured position or velocity. No actual observational covariance, cadence, visibility or instrument noise.","Greedy design with numerical ridge; not globally optimal. Step/resolution difference is not rigorous error bound. Synthetic recovery uses same model. Weak modes are not physical invariants. No independent NHC certificate or risk inference."]}
    (out/"identifiability_result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",default="runs/identifiability");p.add_argument("--frozen",required=True);p.add_argument("--seconds",type=float,default=600);a=p.parse_args()
    r=run(a.out,a.frozen,a.seconds);print(json.dumps(r,indent=2,allow_nan=False));raise SystemExit(not r["numerical_gate"])
