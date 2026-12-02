#!/usr/bin/env python3
"""NS-DB01: critical Wiener dissipative barrier, numerical entry diagnostics.
Uses the NS-FB 3D periodic dealiased solver. No continuum certificate.
"""
import argparse, json, math
from pathlib import Path
import numpy as np
from ns_fb_unified import NS, dump

def norms(s,h):
    q=np.sqrt(np.sum(abs(h)**2,axis=0))*s.wt
    k=np.sqrt(s.a)
    return np.array([np.sum(q*np.sqrt(s.inv)),np.sum(q),np.sum(q*k)])

def diagnostic(s,h,t):
    f,b,_=s.rhs(h)
    B=f+s.nu*s.a*h
    x,y,z=norms(s,h)
    bx=norms(s,B)[0]
    E=.5*s.dot(h,h); Z=.5*s.dot(h,s.a*h)
    assert E>0 and Z>0 and np.isfinite([x,y,z,bx,E,Z]).all()
    m=Z/E
    transfer=s.dot(s.a*h,B)/E
    dissip=s.nu*(s.dot(s.a*h,s.a*h)/E-2*m*m)
    # P = <Au,B>, D_Z=nu||Au||², E'=-2nu Z.
    zdot=b[1]-b[2]
    tol=1e-10
    assert bx<=y*y+tol*max(1.,y*y)
    assert y*y<=x*z+tol*max(1.,x*z)
    assert abs(zdot/Z-((transfer-dissip)/m-2*s.nu*m))<1e-8*max(1.,abs(zdot/Z))
    if y<s.nu:
        assert zdot<=tol*max(1.,b[2])
    return dict(t=t,Xminus=x,Xzero=y,Xplus=z,ratio=x/s.nu,
                margin=s.nu-x,nonlinear_Xminus=bx,nonlinear_bound=y*y,
                E=E,Z=Z,m=m,C=transfer,D=dissip,mdot=transfer-dissip,Zdot=zdot,
                tail=s.dot(h,s.a*h*s.tail)/(2*Z))

def integrate(n,nu,case,seed,amp,T,refine):
    s=NS(n,nu)
    if case=="osc04":
        x,y,z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing="ij")
        h=s.proj(s.fft(np.array([16*np.sin(y)+np.sin(z),np.zeros_like(x),16*np.sin(x)-16*np.sin(x+y)])))*amp
    else:
        h=s.initial(case,seed)*amp
    rows=[diagnostic(s,h,0.)]
    t=0.;steps=0;budget=np.zeros(4);errE=errZ=0.
    for target in np.linspace(0,T,max(2,round(T*16)+1))[1:]:
        while t<target-1e-12:
            a,ba,u=s.rhs(h)
            dt=min(target-t,refine*min(.025,.5/(nu*max(1,3*s.cut*s.cut)),.35/(max(u,1e-12)*math.sqrt(3)*s.cut)))
            if dt<=0 or steps>80000:raise RuntimeError("step budget")
            b,bb,_=s.rhs(h+dt*a/2);c,bc,_=s.rhs(h+dt*b/2);d,bd,_=s.rhs(h+dt*c)
            h=s.proj(h+dt*(a+2*b+2*c+d)/6)
            budget+=dt*(ba+2*bb+2*bc+bd)/6;t+=dt;steps+=1
        q=diagnostic(s,h,float(target));rows.append(q)
        errE=max(errE,abs(q["E"]-rows[0]["E"]+budget[0])/rows[0]["E"])
        errZ=max(errZ,abs(q["Z"]-rows[0]["Z"]-budget[1]+budget[2])/max(q["Z"],rows[0]["Z"]))
    ts=np.array([r["t"] for r in rows]);xs=np.array([r["Xminus"] for r in rows]);ys=np.array([r["Xzero"] for r in rows]);zs=np.array([r["Xplus"] for r in rows])
    ix=np.flatnonzero(xs<.9*nu);iy=np.flatnonzero(ys<.9*nu)
    j=int(ix[0]) if ix.size else None
    k=int(iy[0]) if iy.size else None
    post=None if j is None else dict(t=float(ts[j]),margin=float(nu-xs[j]),max_ratio=float(max(xs[j:])/nu),max_positive_sample_increment=float(max(0.,np.max(np.diff(xs[j:])) if j+1<len(xs) else 0.)),sampled_BKM_upper_integral=float(np.trapezoid(zs[j:],ts[j:])),conditional_budget=float(xs[j]/(nu-xs[j])))
    summary=dict(N=n,nu=nu,case=case,seed=seed,amp=amp,T=T,step_factor=refine,steps=steps,
      initial_ratio=float(xs[0]/nu),end_ratio=float(xs[-1]/nu),min_ratio=float(xs.min()/nu),max_ratio=float(xs.max()/nu),
      candidate_entry=post,candidate_enstrophy_entry=None if k is None else float(ts[k]),
      max_m=max(r["m"] for r in rows),max_Z=max(r["Z"] for r in rows),end_Z=rows[-1]["Z"],
      max_tail=max(r["tail"] for r in rows),E_balance=errE,Z_balance=errZ,
      audit_pass=bool(errE<1e-3 and errZ<1e-3),universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    return dict(summary=summary,trace=rows)

def compare(a,b):
    return {k:float(np.max(abs(np.array([r[k] for r in a["trace"]])-np.array([r[k] for r in b["trace"]])))/max(1e-12,max(abs(r[k]) for r in b["trace"]))) for k in ("Xminus","Xzero","Xplus","Z","m")}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",choices=("shear","cyclic","tg","phase","coherent","osc04"),required=True)
    p.add_argument("--nu",type=float,required=True);p.add_argument("--amp",type=float,required=True)
    p.add_argument("--seed",type=int,default=17);p.add_argument("--T",type=float,required=True)
    p.add_argument("--grids",default="24,32");p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    assert a.nu>0 and a.amp>0 and a.T>0
    control=integrate(12,.1,"shear",17,.08,.25,1.)
    assert abs(control["summary"]["initial_ratio"]-.8)<1e-10
    assert abs(control["summary"]["end_ratio"]-.8*math.exp(-.025))<1e-8
    grids=[int(n) for n in a.grids.split(",")]
    assert len(grids)>=2 and min(grids)>=12
    rows=[]
    for n in grids:
        r=integrate(n,a.nu,a.case,a.seed,a.amp,a.T,1.);rows.append(r)
        dump(a.out/f"n{n}.json",r);print("NS_DB01_ROW",json.dumps(r["summary"]),flush=True)
    fine=integrate(grids[-1],a.nu,a.case,a.seed,a.amp,a.T,.5)
    dump(a.out/"fine.json",fine)
    space=compare(rows[-2],rows[-1]);time=compare(rows[-1],fine)
    audits=all(r["summary"]["audit_pass"] for r in [*rows,fine])
    resolved=bool(audits and max(space.values())<=.02 and max(time.values())<=.02)
    report=dict(space=space,time=time,audit_pass=audits,numerical_agreement=resolved,fine=fine["summary"],
        scope="Candidate crossings only; resolved modes do not upper bound continuum norm. No residual enclosure, no global proof.",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(a.out/"summary.json",report);print("NS_DB01_SUMMARY",json.dumps(report),flush=True)
    if not audits:raise SystemExit("energy/enstrophy audit failed")
if __name__=="__main__":main()
