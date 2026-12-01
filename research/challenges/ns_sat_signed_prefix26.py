#!/usr/bin/env python3
"""Signed enstrophy prefix with bounded spectral storage; research only.

Exact rational T3 initial-jet screening through native CORE; numerical
Galerkin prefix diagnostics with independent spatial/time refinement.
No automatic import as a proof of whole-space or temporal regularity.
"""
import argparse, hashlib, itertools, json, subprocess, sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_realizability03 as ex

ROOT = Path(__file__).resolve().parents[2]
CUTS = (2, 5, 10)
ALPHAS = tuple(map(Q, ("-4","-2","-1","-1/2","0","1/2","1","2","4")))
GRID = tuple((k,a) for k in CUTS for a in ALPHAS)

def dump(p, x):
    p.write_text(json.dumps(x, sort_keys=True, indent=2)+"\n")
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def require(ok, msg):
    if not ok: raise ValueError(msg)

def fields():
    f = {name:u for name,u,_,_ in ex.witness_fields()}
    two = f["two_shell"]
    train = [(f"two_shell_{a}",ex.vmul(two,Q(a))) for a in (1,2,-1)]
    train += [("shear",f["shear"])]
    hold = [(f"two_shell_{a}",ex.vmul(two,Q(a))) for a in (3,-2,4)]
    hold += [(name,f[name]) for name in ("pressure","max_stretch")]
    # Same energy, distinct periodic spatial scale, not R3 concentration.
    hold += [("frequency_scaled_3",tuple({tuple(3*x for x in k):v for k,v in p.items()} for p in two))]
    return train,hold

def jet(name,u):
    a=ex.audit(u)
    w=ex.curl(u); C=ex.adv(u,u); _,gp=ex.pressure(C)
    ut=ex.vadd(ex.vlap(u),ex.vmul(ex.vadd(C,gp),-1))
    wt=ex.curl(ut)
    E,Z=ex.inner(u,u)/2,ex.inner(w,w)/2
    P,D=Q(a["stretch_integral"]),Q(a["enstrophy_dissipation"])
    zt=ex.inner(w,wt)
    require(Z>0 and zt==P-D and Q(a["E_dot"])==-2*Z,"jet budget")
    entries=[]
    for k in CUTS:
        wh,wht=ex.filtered(w,k),ex.filtered(wt,k)
        H,Ht=ex.inner(wh,wh)/2,ex.inner(wh,wht)
        require(0<=H<=Z,"high enstrophy split")
        fp=(Ht*(1+Z)-H*zt)/(1+Z)**2
        entries.append(dict(k2=k,H=str(H),H_dot=str(Ht),f_dot=str(fp)))
    return dict(name=name,field=ex.serial(u),E=str(E),Z=str(Z),P=str(P),D=str(D),
                Z_dot=str(zt),bands=entries)

def required(row,k,alpha):
    Z=Q(row["Z"]); zt=Q(row["Z_dot"])
    fp=Q(next(b["f_dot"] for b in row["bands"] if b["k2"]==k))
    return max(Q(0),(zt/(1+Z)-alpha*fp)/Z)

def native(out,tag,n,pool):
    pool=set(pool)
    clauses=[list(range(1,n+1))]
    clauses.extend([-i,-j] for i,j in itertools.combinations(range(1,n+1),2))
    clauses.extend([-i] for i in range(1,n+1) if i not in pool)
    p=out/(tag+".cnf"); c=out/(tag+".cert")
    p.write_text("p cnf %d %d\n"%(n,len(clauses))+"".join(" ".join(map(str,x))+" 0\n" for x in clauses))
    expected="SAT" if pool else "UNSAT"
    r=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(p),str(c),
         "--seconds","10","--audit-seconds","15"],text=True,capture_output=True,timeout=35)
    require(r.returncode==0 and json.loads(r.stdout)["status"]==expected,"native decision incomplete")
    v=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(p),str(c),
         "10" if pool else "20","--seconds","15"],text=True,capture_output=True,timeout=25)
    require(v.returncode==0 and json.loads(v.stdout)["status"]==expected,"independent audit")
    selected=None
    if pool:
        words=c.read_text().split(); require(words[0]=="v","model header")
        pos=[int(x) for x in words[1:] if int(x)>0]
        require(len(pos)==1 and pos[0] in pool,"wrong native selection")
        selected=pos[0]
    return dict(tag=tag,status=expected,selected=selected,pool_size=len(pool),
                cnf_sha256=digest(p),certificate_sha256=digest(c))

def temporal(u,n,H,k2,alpha,T=.25):
    import numpy as np
    from scipy.fft import fftn,ifftn
    k=np.rint(np.fft.fftfreq(n)*n).astype(int)
    K=np.array(np.meshgrid(k,k,k,indexing="ij")); A=np.sum(K*K,axis=0)
    mask=np.max(abs(K),axis=0)<=((n-1)//3)
    inv=np.divide(1.,A,out=np.zeros_like(A,dtype=float),where=A!=0)
    axes=(1,2,3)
    def proj(h): return (h-K*np.sum(K*h,axis=0)*inv)*mask
    def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def nonlinear(h):
        v=ifftn(h,axes=axes,norm="forward").real
        w=ifftn(1j*cross(K,h),axes=axes,norm="forward").real
        return proj(fftn(cross(v,w),axes=axes,norm="forward"))
    def rhs(h): return nonlinear(h)-A*h
    h=np.zeros((3,n,n,n),dtype=complex)
    for j,p in enumerate(u):
        for q,(re,im) in p.items():
            require(max(map(abs,q))<=((n-1)//3),"initial field truncated")
            h[(j,)+tuple(x%n for x in q)]=complex(float(re),float(im))
    h=proj(h)
    def measure(h):
        s=np.sum(abs(h)**2,axis=0)
        return (.5*s.sum(),.5*(A*s).sum(),.5*(A*s*(A>=k2)).sum())
    steps=round(T*H);dt=T/steps
    rows=[measure(h)]
    for _ in range(steps):
        a=rhs(h);b=rhs(h+dt*a/2);c=rhs(h+dt*b/2);d=rhs(h+dt*c)
        h=proj(h+dt*(a+2*b+2*c+d)/6)
        rows.append(measure(h))
    r=np.asarray(rows); E,Z,B=r.T
    require(np.isfinite(r).all() and np.all(E>0) and np.all(Z>0),"nonfinite trajectory")
    require(np.all(B>=0) and np.all(B<=Z+1e-10),"spectral split")
    t=np.linspace(0,T,steps+1)
    tau=(E[0]-E)/2
    require(np.all(tau[1:]>0) and np.all(np.diff(E)<=1e-7),"energy not decreasing")
    tau_q=np.r_[0,np.cumsum((Z[:-1]+Z[1:])*dt/2)]
    log=np.log((1+Z)/(1+Z[0]));f=B/(1+Z)
    raw=log[1:]/tau[1:]; corr=(log[1:]-float(alpha)*(f[1:]-f[0]))/tau[1:]
    return dict(N=n,H=H,T=T,peak_Z_ratio=float(max(Z)/Z[0]),
                raw_sampled_prefix_kappa=float(max(0,max(raw))),
                corrected_sampled_prefix_kappa=float(max(0,max(corr))),
                log_growth_end=float(log[-1]),energy_clock_end=float(tau[-1]),
                energy_quadrature_error=float(max(abs(tau-tau_q))),
                samples=np.column_stack((t,E,Z,B,tau,log,f)).tolist())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True); a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    train,hold=fields()
    tr=[jet(*x) for x in train];ho=[jet(*x) for x in hold]
    dump(out/"jets.json",dict(train=tr,holdout=ho))
    # Replay from immutable fields, not accepted metadata or a solver's verdict.
    r=json.loads((out/"jets.json").read_text())
    require(r==dict(train=[jet(*x) for x in train],holdout=[jet(*x) for x in hold]),"jet replay drift")
    scores=[max(required(row,k,alpha) for row in tr) for k,alpha in GRID]
    best=min(range(len(GRID)),key=lambda i:(scores[i],abs(GRID[i][1]),GRID[i][0],GRID[i][1]))
    k,alpha=GRID[best];kap=scores[best]
    base=max(required(row,CUTS[0],Q(0)) for row in tr)
    queries=[native(out,"best",len(GRID),[best+1]),
             native(out,"strictly_better",len(GRID),[i+1 for i,s in enumerate(scores) if s<kap]),
             native(out,"holdout_violation",len(ho),[i+1 for i,row in enumerate(ho) if required(row,k,alpha)>kap])]
    dump(out/"catalog.json",[dict(k2=kk,alpha=str(aa),training_kappa=str(s)) for (kk,aa),s in zip(GRID,scores)])
    runs=[]
    for name,u in [train[0],train[1],hold[0],hold[1]]:
        exact=jet(name,u)
        for N,H in ((16,256),(24,256),(24,512)):
            rec=temporal(u,N,H,k,alpha)
            samples=rec.pop("samples")
            require(abs(samples[0][1]-float(Q(exact["E"])))<1e-9 and
                    abs(samples[0][2]-float(Q(exact["Z"])))<1e-9,"initial numerical normalization")
            dump(out/f"{name}_{N}_{H}.json",samples)
            runs.append(dict(case=name,**rec))
    summary=dict(scope="T3 exact initial jets and finite sampled Galerkin prefixes; no continuous enclosure",
        candidates=len(GRID),training_cases=len(tr),holdout_cases=len(ho),
        selected=dict(k2=k,alpha=str(alpha),training_kappa=str(kap),uncorrected_training_kappa=str(base)),
        native_queries=queries,holdout=[dict(name=x["name"],required_kappa=str(required(x,k,alpha))) for x in ho],
        temporal=runs,unproved_obligation="Bound signed prefix uniformly for arbitrary smooth R3 data, with endpoint-independent constants; initial and finite samples do not imply this.",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary)
    print("NS_ORCH26_SUMMARY",json.dumps(summary),flush=True)
if __name__=="__main__":main()
