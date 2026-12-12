"""Prospective finite Fourier-Galerkin NS test, not a continuum certificate."""
import argparse, csv, json
from pathlib import Path
import numpy as np
from scipy.fft import fftn, ifftn

def run(n, dt, nu, case, end, out):
    k = np.fft.fftfreq(n, 1/n)
    K = np.array(np.meshgrid(k,k,k,indexing="ij"))
    k2 = np.sum(K*K,axis=0)
    safe = np.where(k2==0,1,k2)
    mask = np.max(abs(K),axis=0)<n/3
    def ft(x): return fftn(x,axes=(-3,-2,-1),workers=1)/n**3
    def inv(x): return (ifftn(x,axes=(-3,-2,-1),workers=1)*n**3).real
    def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def proj(x): return (x-K*np.sum(K*x,axis=0)/safe)*mask
    def curl(x): return 1j*cross(K,x)
    x,y,z = np.meshgrid(*(np.arange(n)*2*np.pi/n,)*3,indexing="ij")
    if case=="tg":
        U=proj(ft(np.array([np.sin(x)*np.cos(y)*np.cos(z),
                            -np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)])))
    elif case=="random":
        rng=np.random.default_rng(20261211)
        U=np.zeros((3,n,n,n),complex)
        a=fftn(rng.normal(size=(3,12,12,12)),axes=(-3,-2,-1))/12**3
        idx=np.fft.fftfreq(12,1/12).astype(int)
        for i in range(12):
            for j in range(12):
                for l in range(12):
                    if max(abs(idx[i]),abs(idx[j]),abs(idx[l]))<=3:
                        U[:,idx[i]%n,idx[j]%n,idx[l]%n]=a[:,i,j,l]
        U=proj(U); U[:,0,0,0]=0
    else: raise ValueError(case)
    U/=np.sqrt(np.sum(abs(U)**2))
    def rhs(u): return proj(ft(cross(inv(u),inv(curl(u)))))-nu*k2*u
    def tangent(u,v):
        return proj(ft(cross(inv(v),inv(curl(u)))+
                       cross(inv(u),inv(curl(v)))))-nu*k2*v
    def diag(u,t):
        v=rhs(u); w=tangent(u,v)
        z=.5*np.sum(k2*abs(u)**2)
        f=np.real(np.sum(k2*np.conj(u)*v))
        fp=np.sum(k2*abs(v)**2)+np.real(np.sum(k2*np.conj(u)*w))
        # third time derivative of Z = F''; instantaneous value only.
        q=tangent(u,w)+2*proj(ft(cross(inv(v),inv(curl(v)))))
        fpp=3*np.real(np.sum(k2*np.conj(v)*w))+np.real(np.sum(k2*np.conj(u)*q))
        e=.5*np.sum(abs(u)**2)
        div=np.max(abs(np.sum(K*u,axis=0)))
        tail=np.sum(k2*abs(u)**2*(np.max(abs(K),axis=0)>=.8*n/3))/(2*z)
        cfl=dt*np.max(np.sum(abs(inv(u)),axis=0))*n/(2*np.pi)
        return dict(t=t,E=float(e),Z=float(z),F=float(f),Fp=float(fp),Fpp=float(fpp),
                    div=float(div),tail=float(tail),cfl=float(cfl))
    steps=round(end/dt); stride=round(.05/dt)
    assert stride>=1 and abs(stride*dt-.05)<1e-10
    rows=[diag(U,0.)]
    for i in range(1,steps+1):
        a=rhs(U); b=rhs(U+dt*a/2); c=rhs(U+dt*b/2); d=rhs(U+dt*c)
        U=proj(U+dt*(a+2*b+2*c+d)/6)
        if i%stride==0:
            row=diag(U,i*dt)
            assert all(np.isfinite(list(row.values())))
            assert row["div"]<1e-9 and row["cfl"]<.8
            rows.append(row)
    out.mkdir(parents=True,exist_ok=True)
    with (out/"trace.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys()); writer.writeheader(); writer.writerows(rows)
    events=[]
    for a,b in zip(rows,rows[1:]):
        if a["F"]*b["F"]<0:
            events.append(dict(lo=a["t"],hi=b["t"],direction="growth_to_decay" if a["F"]>0 else "decay_to_growth"))
    predictions=[]
    for horizon in [.1,.2]:
        lag=round(horizon/.05)
        for i,a in enumerate(rows[:-lag]):
            b=rows[i+lag]
            p=a["F"]+horizon*a["Fp"]
            p2=p+.5*horizon**2*a["Fpp"]
            # Future samples are used ONLY for scoring. No sampled bound is a rigorous remainder.
            cross_seen=any(x["F"]*y["F"]<0 for x,y in zip(rows[i:i+lag],rows[i+1:i+lag+1]))
            cross_pred=a["F"]*p<0
            predictions.append(dict(t=a["t"],h=horizon,actual=b["F"],linear=p,quadratic=p2,
                                    baseline=a["F"],cross_seen=int(cross_seen),cross_pred=int(cross_pred)))
    with (out/"predictions.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=predictions[0].keys()); writer.writeheader(); writer.writerows(predictions)
    metrics={}
    for h in [.1,.2]:
        rr=[p for p in predictions if p["h"]==h]
        metrics[str(h)]={name+"_mae":float(np.mean([abs(p[name]-p["actual"]) for p in rr])) for name in ["baseline","linear","quadratic"]}
        metrics[str(h)].update({name:sum(p["cross_pred"]==pred and p["cross_seen"]==obs for p in rr)
                                for name,pred,obs in [("tp",1,1),("fp",1,0),("fn",0,1),("tn",0,0)]})
    summary=dict(n=n,dt=dt,nu=nu,case=case,end=end,events=events,metrics=metrics,
                 max_tail=max(r["tail"] for r in rows),max_cfl=max(r["cfl"] for r in rows),
                 max_div=max(r["div"] for r in rows),scope="periodic finite-mode, sampled sign changes only")
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--n",type=int,required=True); p.add_argument("--dt",type=float,required=True)
    p.add_argument("--nu",type=float,required=True); p.add_argument("--case",choices=["tg","random"],required=True)
    p.add_argument("--end",type=float,default=4); p.add_argument("--out",type=Path,required=True)
    a=p.parse_args(); run(a.n,a.dt,a.nu,a.case,a.end,a.out)
