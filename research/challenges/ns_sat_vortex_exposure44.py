#!/usr/bin/env python3
"""EXPOSURE44: replay EXPOSURE40 on higher grids, couple local and spectral budgets.
Only sampled periodic Galerkin diagnostics, not interval or R3 certificates.
"""
import argparse, hashlib, json, math, subprocess
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_vortex_exposure40 as old

CONFIGS=((96,1),(96,2),(128,1))
WORKER_BLOB="914a334a1726c7a803c913dbe18aa1f753a79611"
SCOPE="T3_SAMPLED_EXPOSURE_CONCENTRATION44_ONLY"
def req(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,d):
    p.write_text(json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+"\n")
def blob(p):
    return subprocess.check_output(["git","hash-object",str(p)],cwd=old.ROOT,text=True).strip()
def verify_sources():
    req(blob(old.PARENT)==old.BLOB,"pinned parent drift")
    req(blob(Path(old.__file__))==WORKER_BLOB,"pinned EXPOSURE40 drift")
def exact(out):
    # Rational replay on the existing local catalogue; no PDE admission.
    count=zero=0
    for i in range(len(old.WS)):
        for j in range(len(old.SS)):
            for k in range(len(old.GS)):
                for l in range(len(old.NUS)):
                    row=old.row(i,j,k,l)
                    old.audit(row)
                    a,p,d=(Q(row[x]) for x in ("w2","P","D"))
                    nu=old.NUS[l]
                    for rho in (Q(0),Q(1,3),Q(7),Q(31,2)):
                        s=p-nu*d+nu*rho*a
                        positive=max(s,Q(0)); negative=max(-s,Q(0))
                        req(s==positive-negative,"signed split")
                        req(positive<=a*(Q(row["Vfull"])/2+nu*rho),"shifted upper bound")
                        if a==0:
                            req(s==-nu*d and positive==0,"zero-vorticity loss")
                            zero+=1
                        else:
                            g=2*s/a
                            req(a*g/2==s,"weighted shift")
                        count+=1
    # Finite spectral weights check D_rho = nu*m*variance and the two thresholds.
    spectra=0
    for weights in ((1,1,1),(1,3,7),(9,2,1),(0,1,0),(2,0,5)):
        for rates in ((1,2,9),(0,3,17),(5,5,5)):
            w=list(map(Q,weights)); lam=list(map(Q,rates)); m=sum(w)
            rho=sum(x*y for x,y in zip(w,lam))/m
            j=sum(x*y*y for x,y in zip(w,lam))
            v=sum(x*(y-rho)**2 for x,y in zip(w,lam))
            req(v==j-m*rho*rho and v>=0,"spectral variance")
            spectra+=1
    dump(out/"exact.json",dict(scope="FINITE_RATIONAL_IDENTITY_REPLAY",cases=count,zero_cases=zero,spectral_cases=spectra,native_CORE="NOT_RUN_THIS_PANEL",universal_regularity="UNKNOWN"))
    print("EXPOSURE44_EXACT",count,zero,spectra,flush=True)

def numeric(out,n,refine,T):
    import numpy as np
    verify_sources()
    source=old.PARENT.read_text()
    def once(a,b):
        nonlocal source
        req(source.count(a)==1,"parent marker drift: "+a[:70])
        source=source.replace(a,b)
    # The 32 grid is only a short smoke control; full run uses original 96/128 profiles.
    once("require(n in (64,96,128)","require(n in (32,64,96,128)")
    once("        sample.append(v);prev=v",
         "        exposure_observe(t,w,grad,np.stack([ifft(1j*k[j]*(1j*cross(k,u))) for j in range(3)],axis=1),nu,d['E'])\n        sample.append(v);prev=v")
    lines=[x for x in source.splitlines() if x.startswith("    result.update(source=SOURCE, nu=nu, prefix_4=")]
    req(len(lines)==1,"parent report marker")
    once(lines[0],"    result.update(source=SOURCE, nu=nu)")
    rows=[]
    def observer(t,w,grad,G,nu,E):
        old.capture(np,rows,t,w,grad,G,nu)
        r=rows[-1]; Z=r["Z"]; rho=Z/E
        a=np.sum(w*w,axis=0)
        p=np.einsum("ixyz,ijxyz,jxyz->xyz",w,grad,w)
        d=np.sum(G*G,axis=(0,1))
        s=p-nu*d+nu*rho*a
        fplus=float(np.mean(np.maximum(s,0)))
        fminus=float(np.mean(np.maximum(-s,0)))
        F=r["P"]-r["D"]+2*nu*Z*Z/E
        Drho=r["D"]-2*nu*Z*Z/E
        qfullplus=float(np.mean(np.maximum(p-nu*d,0)))
        shift_bound=qfullplus+2*nu*rho*Z
        defect=abs(float(np.mean(s))-F)
        split_defect=abs(fplus-fminus-F)
        scale=max(1.,abs(F),fplus,fminus,r["D"])
        req(max(defect,split_defect)<1e-9*scale,"local-global signed budget")
        req(Drho>=-1e-9*scale,"negative spectral capacity")
        req(fplus<=shift_bound+1e-9*scale,"shifted positive potential bound")
        req(abs(r["D"]-r["Dmag"]-r["Ddir"]-r["zero_gradient_loss"])<1e-9*scale,"full gradient split")
        r.update(E=E,rho=rho,Drho=Drho,F=F,rhodot=F/E,Fplus_local=fplus,Fminus_local=fminus,
                 weighted_full_positive=qfullplus,shift_bound=shift_bound,
                 local_global_defect=defect,split_defect=split_defect)
    env=dict(__name__="drnas_exposure44_parent",exposure_observe=observer)
    exec(compile(source,str(old.PARENT)+"#exposure44", "exec"),env)
    raw=out/"parent"; raw.mkdir()
    env["numeric"](raw,n,refine,T)
    par=json.loads((raw/"summary.json").read_text())
    samples=json.loads((raw/"samples.json").read_text())
    req(len(rows)==len(samples)==int(T*32)+1,"sample grid")
    for a,b in zip(rows,samples):
        for k in ("t","E","Z","P","D"):
            req(abs(a[k]-b[k])<=1e-7*max(1,abs(b[k])),"independent spectral replay "+k)
        f=b["P"]-b["D"]+2*par["nu"]*b["Z"]**2/b["E"]
        req(abs(a["F"]-f)<1e-7*max(1,abs(f)),"spectral F replay")
    def sampled_integral(i,m,tag,key):
        m=min(i,m)
        if not m:return 0.
        v=[rows[i-j][tag][key][j] for j in range(m+1)]
        return (sum(v)-.5*(v[0]+v[-1]))/32.
    envelopes={}
    for m in old.HSTEPS:
        h=str(m/32); envelopes[h]={}
        for tag in ("raw","angular","full"):
            envelopes[h][tag]={key:max(sampled_integral(i,m,tag,key) for i in range(len(rows))) for key in ("layer_nash","layer_heat_proxy")}
        for key in ("layer_nash","layer_heat_proxy"):
            a,b,c=(envelopes[h][tag][key] for tag in ("raw","angular","full"))
            req(c<=b+1e-9 and b<=a+1e-9,"sampled integral order")
    peaks={tag:{key:max(r[tag][key] for r in rows) for key in ("max","mean","active_fraction")} for tag in ("raw","angular","full")}
    def trap(vals):
        return sum((rows[i+1]["t"]-rows[i]["t"])*(vals[i+1]+vals[i])*.5 for i in range(len(rows)-1))
    net=trap([r["rhodot"] for r in rows])
    pos=trap([r["Fplus_local"]/r["E"] for r in rows])
    neg=trap([r["Fminus_local"]/r["E"] for r in rows])
    drho=rows[-1]["rho"]-rows[0]["rho"]
    crosses=[dict(lo=a["t"],hi=b["t"],from_F=a["F"],to_F=b["F"]) for a,b in zip(rows,rows[1:]) if a["F"]*b["F"]<0]
    ans=dict(scope=SCOPE,n=n,refine=refine,T=T,sample_count=len(rows),nu=par["nu"],
        parent_blob=old.BLOB,exposure40_blob=WORKER_BLOB,numpy_version=np.__version__,
        parent_peak_Z=par["peak_Z"],parent_Z_final=par["Z_final"],parent_crossing=par["first_sampled_crossing"],
        parent_tail=par["max_near_dealias_tail"],parent_energy_error=par["max_energy_error"],
        parent_enstrophy_error=par["max_enstrophy_error"],parent_steps=par["steps"],peaks=peaks,sampled_envelopes=envelopes,
        max_gradient_identity=max(x["identity_error"] for x in rows),
        max_local_global_defect=max(x["local_global_defect"] for x in rows),
        max_split_defect=max(x["split_defect"] for x in rows),
        concentration=dict(rho0=rows[0]["rho"],rhoT=rows[-1]["rho"],max_rho=max(r["rho"] for r in rows),
           F_crossings=crosses,positive_F_samples=sum(r["F"]>0 for r in rows),negative_F_samples=sum(r["F"]<0 for r in rows),
           signed_integral=net,local_positive_integral=pos,local_negative_integral=neg,
           split_integral_defect=abs(net-pos+neg),rho_change=drho,sampled_trapezoid_defect=abs(drho-net)),
        actual_R3_exposure_bound="UNKNOWN",continuous_T3_bound="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"exposure_samples.json",rows);dump(out/"summary.json",ans)
    print("EXPOSURE44_GRID",json.dumps(ans),flush=True)

def collect(root,out):
    summaries=[]; traces=[]
    for n,r in CONFIGS:
        path=root/("exposure44-%d-%d"%(n,r))
        a=json.loads((path/"summary.json").read_text()); b=json.loads((path/"exposure_samples.json").read_text())
        req((a["scope"],a["n"],a["refine"],a["T"],a["sample_count"])==(SCOPE,n,r,3.,97),"foreign summary")
        req(a["parent_blob"]==old.BLOB and a["exposure40_blob"]==WORKER_BLOB,"source mismatch")
        req(len(b)==97 and all(abs(x["t"]-i/32)<1e-12 for i,x in enumerate(b)),"foreign trace")
        summaries.append(a);traces.append(b)
    def rel(x,y):return abs(x-y)/max(1e-8,abs(y))
    def diff(a,b):
        vals=[rel(a[k],b[k]) for k in ("parent_peak_Z","parent_Z_final")]
        for t in ("raw","angular","full"):
            vals.extend(rel(a["peaks"][t][z],b["peaks"][t][z]) for z in ("max","mean","active_fraction"))
            vals.extend(rel(a["sampled_envelopes"][h][t][k],b["sampled_envelopes"][h][t][k]) for h in a["sampled_envelopes"] for k in ("layer_nash","layer_heat_proxy"))
        return max(vals)
    def trace_diff(a,b):
        return {k:max(abs(x[k]-y[k]) for x,y in zip(a,b))/max(1e-8,max(abs(y[k]) for y in b))
                for k in ("rho","F","Drho","Fplus_local","Fminus_local","Dmag","Ddir","weighted_full_positive")}
    space=diff(summaries[0],summaries[2]);time=diff(summaries[0],summaries[1])
    cs=trace_diff(traces[0],traces[2]);ct=trace_diff(traces[0],traces[1])
    gates=dict(space=space<=.05,time=time<=.02,
        coupling_space=max(cs.values())<=.05,coupling_time=max(ct.values())<=.02,
        tail=max(x["parent_tail"] for x in summaries)<=.05,
        balance=max(x["parent_energy_error"] for x in summaries)<1e-5 and max(x["parent_enstrophy_error"] for x in summaries)<1e-4)
    result=dict(scope=SCOPE,configs=CONFIGS,max_space_difference=space,max_time_difference=time,
        coupling_space=cs,coupling_time=ct,gates=gates,
        diagnostic_status="SAMPLED_QUALIFIED" if all(gates.values()) else "UNKNOWN_REFINEMENT_REQUIRED",
        rows=summaries,actual_R3_exposure_bound="UNKNOWN",continuous_T3_bound="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",result)
    print("EXPOSURE44_SUMMARY",json.dumps({k:v for k,v in result.items() if k!="rows"}),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mode",choices=("exact","numeric","collect"),required=True);p.add_argument("--n",type=int,default=96)
    p.add_argument("--refine",type=int,default=1);p.add_argument("--T",type=float,default=3.);p.add_argument("--root",type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    if a.mode=="exact":verify_sources();exact(a.out)
    elif a.mode=="numeric":
        req((a.n,a.refine,a.T) in ((32,1,.0625),)+tuple((n,r,3.) for n,r in CONFIGS),"unregistered profile")
        numeric(a.out,a.n,a.refine,a.T)
    else:req(a.root is not None,"missing artifact root");collect(a.root,a.out)
if __name__=="__main__":main()
