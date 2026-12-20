#!/usr/bin/env python3
"""CAPTURE-ACTIVE-G-JPLUS01: sampled, signed active-clock audit.

No continuum certificate, fitted universal constant, or proof-memory update.
H and G come from directional derivatives of the full Galerkin RHS, not
finite differences of the integrated ledger. Split at interpolated H=0.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

U_KEYS = ("U_stretch", "U_transport", "U_deform", "U_pressure", "U_visc")
D_KEYS = ("Ddot_stretch", "Ddot_transport", "Ddot_visc")

def need(ok, msg):
    if not ok:
        raise ValueError(msg)

def audit(rows, nu):
    need(len(rows) >= 2 and nu > 0, "missing trajectory or viscosity")
    parts = (*U_KEYS, "P_projection_residual", *D_KEYS, "D_split_residual")
    totals = dict.fromkeys(parts, 0.)
    positive = dict.fromkeys(parts, 0.)
    negative = dict.fromkeys(parts, 0.)
    def components(r):
        z = r["Z"]
        need(z > 0, "nonpositive Z")
        den = 2*z**3
        out = {k:r[k] for k in U_KEYS}
        out["P_projection_residual"] = r["Pdot"]/den - sum(out.values())
        for k in D_KEYS:
            out[k] = -r[k]/den
        out["D_split_residual"] = -r["Ddot"]/den - sum(out[k] for k in D_KEYS)
        return out
    cs = [components(r) for r in rows]
    split = max(abs(sum(c.values())-r["G"])/(1+abs(r["G"])) for r,c in zip(rows,cs))
    need(split < 1e-8, "signed source mismatch")
    h_error = max(abs(r["H"]-(r["P"]-r["D"])/(2*r["Z"]**2))/(1+abs(r["H"])) for r in rows)
    need(h_error < 1e-8, "H normalization mismatch")
    k0 = max(rows[0]["H"],0.)
    clock0 = rows[0]["tau"]
    clock_budget = rows[0]["E"]/(2*nu)
    j = signed = drive = brake = active = maxerr = maxrel = maxprefix = maxclockrate = 0.
    episode = None
    episodes = []
    peak = k0
    energy_error = 0.
    trajectory = [{"t":rows[0]["t"],"tau":clock0,"K":k0,"J_plus":0.,"signed_G_active":0.}]
    for i,(p,q) in enumerate(zip(rows,rows[1:])):
        h0,h1 = p["H"],q["H"]
        span = q["tau"]-p["tau"]
        need(q["t"]>p["t"] and span>0, "clock reversal or unresolved clock")
        energy_error=max(energy_error,abs(span-(q["t"]-p["t"])*(p["Z"]+q["Z"])/2))
        if max(h0,h1)>0:
            a = 0. if h0>=0 else -h0/(h1-h0)
            b = 1. if h1>=0 else -h0/(h1-h0)
            if b>a:
                d = span*(b-a)
                def ends(x,y): return x+a*(y-x), x+b*(y-x)
                def integral(x,y):
                    u,v=ends(x,y)
                    return d*(u+v)/2
                def posint(x,y):
                    u,v=ends(x,y)
                    if min(u,v)>=0: return d*(u+v)/2
                    if max(u,v)<=0: return 0.
                    return d*max(u,v)**2/(2*abs(v-u))
                ha,hb=ends(h0,h1)
                ga,gb=ends(p["G"],q["G"])
                # Exact integral for squared linear H on the active interval.
                j_inc=4*d*(ha*ha+ha*hb+hb*hb)/3
                g_inc=d*(ga+gb)/2
                if episode is None:
                    episode=dict(t_start=p["t"]+a*(q["t"]-p["t"]),J_plus=0.,signed_G=0.,tau_active=0.)
                episode["J_plus"]+=j_inc
                episode["signed_G"]+=g_inc
                episode["tau_active"]+=d
                active+=d; j+=j_inc; signed+=g_inc
                dr=posint(p["G"],q["G"])
                drive+=dr; brake+=dr-g_inc
                for key in parts:
                    x,y=cs[i][key],cs[i+1][key]
                    z=integral(x,y)
                    pp=posint(x,y)
                    totals[key]+=z; positive[key]+=pp; negative[key]+=z-pp
                maxerr=max(maxerr,abs(j+max(hb,0.)-k0-signed))
                maxprefix=max(maxprefix,signed)
                elapsed=p["tau"]+b*span-clock0
                if elapsed>0: maxclockrate=max(maxclockrate,signed/elapsed)
        if episode is not None and h1<=0:
            frac=1. if h1==0 else (h0/(h0-h1) if h0>0 else 0.)
            episode["t_end"]=p["t"]+frac*(q["t"]-p["t"])
            episode["closed"]=True
            episodes.append(episode); episode=None
        k=max(h1,0.)
        peak=max(peak,k)
        err=abs(j+k-k0-signed)
        maxerr=max(maxerr,err)
        maxrel=max(maxrel,err/(1+j+k0+drive+brake))
        trajectory.append(dict(t=q["t"],tau=q["tau"],K=k,J_plus=j,signed_G_active=signed))
    if episode is not None:
        episode["t_end"]=rows[-1]["t"]; episode["closed"]=False; episodes.append(episode)
    result=dict(scope="SAMPLED_GALERKIN_ONLY",universal_bound="UNKNOWN",regularity_R3="OPEN",
        samples=len(rows),T=rows[-1]["t"],K0=k0,K_max=peak,K_end=max(rows[-1]["H"],0.),
        J_plus=j,signed_G_active=signed,positive_G_active=drive,negative_G_active=-brake,
        active_clock=active,clock_used=rows[-1]["tau"]-clock0,clock_budget=clock_budget,
        max_sampled_signed_prefix=maxprefix,empirical_prefix_clock_coefficient=maxclockrate,
        signed_components=totals,positive_components=positive,negative_components=negative,
        max_normalized_source_split_error=split,max_H_normalization_error=h_error,
        max_active_identity_quadrature_error=maxerr,relative_identity_error=maxrel,
        max_clock_step_quadrature_error=energy_error,episodes=episodes,
        reactivations=max(0,len(episodes)-1),
        note="Active intervals are linearly interpolated in tau; all source integrals and prefix screens are sampled. G components retain their signs and projection residuals. Pressure is the full projected pressure term, not a trace/deviatoric split.")
    return result,trajectory

def one(folder):
    from fractions import Fraction
    spec=json.loads((folder/"spec.json").read_text())
    with (folder/"history.csv").open() as f:
        rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    need(len(rows)==spec["steps"]+1 and abs(rows[-1]["t"]-spec["T"])<1e-9, "incomplete run")
    need(all(math.isfinite(x) for r in rows for x in r.values()), "nonfinite")
    report,trace=audit(rows,float(Fraction(str(spec["nu"]))))
    report["spec"]=spec
    native=json.loads((folder/"summary.json").read_text())
    scales=json.loads((folder/"scale_audit.json").read_text())
    dual=json.loads((folder/"second_solver.json").read_text())
    report["max_tail"]=scales["max_tail"]
    report["max_field_error"]=dual["max_field_error"]
    report["native_energy_error"]=native["E_error"]
    report["native_enstrophy_error"]=native["Z_error"]
    report["native_projected_Pdot_relative"]=native["projected_Pdot_relative"]
    report["status"]="REFINE" if (scales["warning_samples"] or report["relative_identity_error"]>1e-3) else "SAMPLED_ONLY"
    return report,trace

def selftest():
    def row(t,h,g):
        r=dict(t=t,tau=t,E=4.-.2*t,Z=1.,H=h,G=g,P=2*h,D=0.,Pdot=2*g,Ddot=0.)
        r.update(dict.fromkeys((*U_KEYS,*D_KEYS),0.))
        r["U_stretch"]=g
        return r
    r,_=audit([row(0,1,4),row(1,1,4)],.1)
    need(abs(r["J_plus"]-4)<1e-12 and r["max_active_identity_quadrature_error"]<1e-12,"positive constant")
    r,_=audit([row(0,-1,4),row(1,-1,4)],.1)
    need(r["J_plus"]==0 and r["signed_G_active"]==0,"negative control")
    r,_=audit([row(0,1,0),row(1,-1,0),row(2,1,0)],.1)
    need(abs(r["J_plus"]-4/3)<1e-12 and r["reactivations"]==1,"zero crossing")
    print("ACTIVE_G_SELFTEST PASS")

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--spec",help="Optional fresh full 3DNS CAPTURE trajectory JSON")
    p.add_argument("--selftest",action="store_true")
    a=p.parse_args()
    if a.selftest: selftest()
    if a.root is None:
        need(a.selftest,"root required"); return
    need(a.out is not None,"out required")
    if a.spec:
        sys.path.insert(0,str(Path(__file__).resolve().parent/"engine"))
        from capture_run import compute
        print("FRESH FULL 3DNS",a.spec,flush=True)
        a.root.parent.mkdir(parents=True,exist_ok=True)
        compute(a.root,json.loads(a.spec))
    paths=sorted(x.parent for x in a.root.rglob("history.csv") if (x.parent/"spec.json").exists())
    need(bool(paths),"no complete trajectories found")
    results={}
    a.out.mkdir(parents=True,exist_ok=True)
    for folder in paths:
        tag=str(folder.relative_to(a.root)).replace("/","__") if folder!=a.root else "root"
        report,trace=one(folder)
        results[tag]=report
        (a.out/(tag+".json")).write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
        with (a.out/(tag+".csv")).open("w") as f:
            writer=csv.DictWriter(f,fieldnames=list(trace[0]))
            writer.writeheader(); writer.writerows(trace)
        print("ACTIVE_G_RESULT",tag,json.dumps({k:report[k] for k in ("K_max","J_plus","signed_G_active","reactivations","relative_identity_error","max_tail","status")}),flush=True)
    (a.out/"summary.json").write_text(json.dumps(dict(scope="RESEARCH_ONLY",universal_bound="UNKNOWN",proof_memory=False,trajectories=results),indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
