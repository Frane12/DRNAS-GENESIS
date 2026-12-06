#!/usr/bin/env python3
"""Phase-lock03: adversarial finite periodic-box experiments; no R3 certificate."""
import argparse, json, math
from pathlib import Path
import numpy as np
from scipy.special import erf
from ns_phase_lock01_empirical import Solver, require

# (amplitude, radius, center, axis, type); all profiles solenoidal before projection.
CASES={
 "strong":[(-1200,1.,(0,0,0),(0,0,1),"strain")],
 "opposed":[(-1200,.9,(-.35,0,0),(0,0,1),"strain"),
            (1100,.75,(.65,.15,0),(1,1,1),"strain"),
            (900,.65,(0,-.55,.2),(1,0,1),"swirl")],
 "nested":[(-1300,1.,(0,0,0),(0,0,1),"strain"),
           (2200,.65,(.2,.1,0),(1,1,0),"swirl"),
           (-2500,.45,(-.15,.1,.15),(0,1,1),"strain")],
 "delayed":[(-900,.65,(-.45,0,0),(0,0,1),"strain"),
            (1800,.85,(.6,.05,0),(1,0,1),"swirl"),
            (-1000,.65,(.1,.7,0),(1,1,0),"strain")]
}
GRIDS={"base":(64,2,1.),"space":(80,2,1.),"box":(96,3,1.),"time":(64,2,.5)}
T=.12
END=.09
WINDOWS=(0.,.005,.015,.03,.06,.09)
SCOPE="T3_MOVING_CENTER_EMPIRICAL_ONLY"

def integ(rows,key):
    return float(np.trapezoid([r[key] for r in rows],[r["s"] for r in rows]))

def ratio(n,d):
    return n/d if d>0 else None

class Adversary(Solver):
    def __init__(self,case,grid):
        n,half,self.dt_factor=GRIDS[grid]
        super().__init__(n,half,0.)
        self.case,self.grid=case,grid
        u=np.zeros_like(self.x)
        self.lengths=[]
        for amp,r,center,axis,kind in CASES[case]:
            require(max(abs(c) for c in center)+r<half,"initial support in box")
            X=(self.x-np.asarray(center)[:,None,None,None])/r
            q=np.sum(X*X,axis=0)
            b=np.maximum(1-q,0)**6
            db=-6*np.maximum(1-q,0)**5
            axis=np.array(axis,dtype=float);axis/=np.linalg.norm(axis)
            if kind=="strain":
                MX=1.5*axis[:,None,None,None]*np.einsum("i,ijkl->jkl",axis,X)-.5*X
                h=np.sum(MX*X,axis=0)
                V=(b+2*q*db/3)*MX-2*db*h*X/3
            else:
                V=b*np.cross(axis[:,None,None,None],X,axisa=0,axisb=0,axisc=0)
            u+=amp*V
            self.lengths.append(r)
        self.v=self.project(self.fft(u))
        # Fixed origin plus one deterministic fluid parcel, identical across grids.
        self.center=np.array([.25,.125,0.],dtype=float)
        self.v0max=float(np.sqrt(np.max(np.sum(self.ifft(self.v)**2,axis=0))))
        self.initial_re_proxy=self.v0max*max(self.lengths) # nu=1, not a local peak Re theorem
        self.max_dt=0.
        self.max_center_step=0.

    def interp(self,field,a):
        # periodic trilinear interpolation, not a validated continuous trajectory
        p=np.mod((a+self.half)/self.dx,self.n)
        j=np.floor(p).astype(int); f=p-j
        value=np.zeros(3)
        for i in (0,1):
            for k in (0,1):
                for l in (0,1):
                    off=np.array([i,k,l])
                    idx=tuple((j+off)%self.n)
                    w=float(np.prod(np.where(off,f,1-f)))
                    value+=w*field[(slice(None),)+idx]
        return value

    def geometry(self,a):
        # Minimum-image distance; cutoff lies strictly inside injectivity radius.
        X=np.mod(self.x-a[:,None,None,None]+self.half,2*self.half)-self.half
        rfull=np.sqrt(np.sum(X*X,axis=0))
        mask=rfull<1.5
        r=rfull[mask]; X=X[:,mask]
        unit=np.divide(X,r,out=np.zeros_like(X),where=r>0)
        v=np.clip(2*(r-1),0,1)
        z=np.clip(1-10*v**3+15*v**4-6*v**5,0,1)
        ann=(r>1)&(r<1.5)
        dz=np.where(ann,2*(-30*v**2+60*v**3-30*v**4),0)
        ddz=np.where(ann,4*(-60*v+180*v*v-120*v**3),0)
        lapz=ddz+np.divide(2*dz,r,out=np.zeros_like(r),where=r>0)
        return mask,r,unit,z,dz,lapz

    def local(self,t,a,adot,v,B,grad2,omega2):
        tau=T-t; root=math.sqrt(tau)
        mask,r,unit,z,dz,lapz=self.geometry(a)
        u=v[:,mask]
        speed2=np.sum(u*u,axis=0); e=speed2/2
        vr=np.sum(u*unit,axis=0)
        ar=np.sum(adot[:,None]*unit,axis=0)
        b=B[mask]
        y=r/root
        W1=np.divide(erf(y/2),y,out=np.full_like(y,1/math.sqrt(math.pi)),where=y>0)
        W2=1/(2+y*y)
        dW1=np.divide(y*np.exp(-y*y/4)/math.sqrt(math.pi)-erf(y/2),y*y,
                      out=np.zeros_like(y),where=y>0)
        W=W1+W2; dW=dW1-2*y/(2+y*y)**2
        damp=W2*(.25+(y*y-6)**2/(4*(y*y+2)**2))
        def mass(x):
            return float(self.dv*np.sum(x))
        H=mass(z*W*e)/root
        H2=mass(z*W2*e)/root
        J=root*mass(z*W*grad2[mask])
        D=mass(z*damp*e)/root
        # exact continuum moving-weight identity in physical coordinates:
        # H_s+J+D=rawF+cutoff+motion, where motion=-tau int e adot.grad(phi).
        F=mass(z*dW*b*vr)
        cutoff=mass(root*W*dz*b*vr+e*(2*dW*dz+root*W*lapz))
        motion=-mass(e*ar*(z*dW+root*W*dz))
        feed=F+cutoff+motion
        S=J+D
        # additive constant in Bernoulli pressure must cancel in full continuum flux
        gauge_residual=mass((z*dW+root*W*dz)*vr)
        # spherical centering is only an approximate auxiliary diagnostic
        bins=np.minimum(29,np.floor(r/.05).astype(int))
        count=np.bincount(bins,minlength=30)
        avg=np.divide(np.bincount(bins,weights=b,minlength=30),count,
                      out=np.zeros(30),where=count>0)
        fc=mass(z*dW*(b-avg[bins])*vr)
        rec=dict(H=H,H2=H2,J=J,D=D,S=S,F=F,centered_F=fc,cutoff=cutoff,motion=motion,
                 feed=feed,feed_pos=max(feed,0.),feed_ratio=ratio(max(feed,0.),S),
                 raw_ratio=ratio(max(F,0.),S),deficit=S-feed,
                 phase_budget=ratio(max(fc,0.)**2,2*H2) or 0.,
                 gauge_residual=gauge_residual,local_peak_vorticity=float(np.sqrt(np.max(omega2[mask]))),
                 center=a.tolist(),center_velocity=adot.tolist())
        require(S>=0 and H>=0,"nonnegative storage and loss")
        require(all(math.isfinite(x) for x in rec.values() if isinstance(x,(int,float))),"finite local fields")
        return rec

    def diag(self,t):
        v,raw=self.state(self.v)
        divraw=1j*np.sum(self.k*raw,axis=0)
        Bhat=-divraw*self.inv
        B=self.ifft(Bhat)
        div_rel=float(np.linalg.norm(np.sum(self.k*self.v,axis=0))/(np.linalg.norm(self.k*self.v)+1e-300))
        pr_rel=float(np.linalg.norm(-self.k2*Bhat-divraw)/(np.linalg.norm(divraw)+1e-300))
        require(div_rel<1e-10 and pr_rel<1e-10,"discrete divergence and Poisson residual")
        grad2=np.zeros_like(self.rad)
        for j in range(3):
            grad=self.ifft(1j*self.k[j]*self.v)
            grad2+=np.sum(grad*grad,axis=0)
        vort=self.ifft(1j*self.cross(self.k,self.v))
        omega2=np.sum(vort*vort,axis=0)
        fixed=self.local(t,np.zeros(3),np.zeros(3),v,B,grad2,omega2)
        moving=self.local(t,self.center,self.interp(v,self.center),v,B,grad2,omega2)
        rec=dict(t=float(t),s=-math.log(T-t),energy=.5*self.dv*float(np.sum(v*v)),
                 enstrophy=.5*self.dv*float(np.sum(omega2)),
                 global_peak_vorticity=float(np.sqrt(np.max(omega2))),
                 global_peak_position=self.x[:,np.unravel_index(np.argmax(omega2),omega2.shape)[0],
                                             np.unravel_index(np.argmax(omega2),omega2.shape)[1],
                                             np.unravel_index(np.argmax(omega2),omega2.shape)[2]].tolist(),
                 divergence_relative=div_rel,bernoulli_poisson_relative=pr_rel,
                 fixed=fixed,moving=moving)
        return rec

    def run(self):
        # 181 outputs including all window boundaries. Same schedule across grids.
        targets=np.linspace(0,END,181)
        t=0.; steps=0
        rows=[self.diag(t)]
        while_index=0
        for target in targets[1:]:
            while t<target-1e-14:
                old=self.ifft(self.v)
                vmax=float(np.sqrt(np.max(np.sum(old*old,axis=0))))
                dt=min(.0005*self.dt_factor,.1*self.dt_factor*self.dx/max(vmax,1e-12),target-t)
                require(dt>0 and math.isfinite(dt),"step size")
                a=self.center.copy(); c0=self.interp(old,a)
                self.step(dt)
                new=self.ifft(self.v)
                c1=self.interp(new,a+dt*c0)
                self.center=a+dt*(c0+c1)/2
                self.max_center_step=max(self.max_center_step,float(np.linalg.norm(self.center-a)))
                self.max_dt=max(self.max_dt,dt)
                t+=dt;steps+=1
                require(steps<40000,"finite computational budget")
            rows.append(self.diag(float(target)))
        reports={}
        for name in ("fixed","moving"):
            data=[dict(t=r["t"],s=r["s"],**r[name]) for r in rows]
            windows=[]
            for a,b in zip(WINDOWS,WINDOWS[1:]):
                rr=[r for r in data if a-1e-13<=r["t"]<=b+1e-13]
                require(abs(rr[0]["t"]-a)<1e-12 and abs(rr[-1]["t"]-b)<1e-12,"window endpoints")
                windows.append(dict(t0=a,t1=b,**summarize(rr)))
            # Multiple thresholds; exact sign of samples is not certified.
            peak=max(abs(r["feed"]) for r in data)
            refeed={}
            for rel in (1e-6,1e-10):
                tol=max(1e-14,rel*peak); seen=False; gap=False; events=[]
                for r in data:
                    if r["feed"]>tol:
                        if seen and gap:events.append(r["t"])
                        seen=True;gap=False
                    elif seen:gap=True
                refeed[str(rel)]=events
            reports[name]=dict(**summarize(data),windows=windows,refeeding=refeed,
                               quadrature_coarse=summarize(data[::2]),
                               max_gauge_residual=max(abs(r["gauge_residual"]) for r in data),
                               max_ratio=max((r["feed_ratio"] for r in data if r["feed_ratio"] is not None),default=0.),
                               center_final=data[-1]["center"])
        result=dict(scope=SCOPE,case=self.case,grid=self.grid,n=self.n,halfwidth=self.half,
                    dx=self.dx,dt_factor=self.dt_factor,nu=1,forcing="zero",
                    T_similarity=T,t_end=END,steps=steps,samples=len(rows),
                    max_dt=self.max_dt,max_center_step=self.max_center_step,
                    initial_velocity_max=self.v0max,initial_Re_proxy=self.initial_re_proxy,
                    initial_energy=rows[0]["energy"],final_energy=rows[-1]["energy"],
                    max_energy_increase=max(0.,max(b["energy"]-a["energy"] for a,b in zip(rows,rows[1:]))),
                    initial_enstrophy=rows[0]["enstrophy"],max_sampled_enstrophy=max(r["enstrophy"] for r in rows),
                    initial_peak_vorticity=rows[0]["global_peak_vorticity"],
                    max_sampled_vorticity=max(r["global_peak_vorticity"] for r in rows),
                    reports=reports,full_series=rows,universal_regularity="UNKNOWN")
        return result

def summarize(rows):
    v={k:integ(rows,k) for k in ("F","feed","feed_pos","J","D","S","cutoff","motion","phase_budget","deficit")}
    delta=rows[-1]["H"]-rows[0]["H"]
    err=delta+v["S"]-v["feed"]
    den=abs(delta)+abs(v["S"])+abs(v["F"])+abs(v["cutoff"])+abs(v["motion"])
    return dict(integrals=v,delta_H=delta,balance_residual=err,balance_relative=abs(err)/max(den,1e-15),
                weighted_positive_ratio=ratio(v["feed_pos"],v["S"]),
                weighted_signed_ratio=ratio(v["feed"],v["S"]),
                min_sampled_deficit=min(r["deficit"] for r in rows))

def aggregate(root,out):
    rows=[json.loads(p.read_text()) for p in root.rglob("summary.json")]
    pairs={(r["case"],r["grid"]):r for r in rows}
    expected={(c,g) for c in CASES for g in GRIDS}
    require(set(pairs)==expected and len(rows)==len(expected),"complete distinct matrix")
    require(all(r["scope"]==SCOPE and r["universal_regularity"]=="UNKNOWN" and r["t_end"]==END for r in rows),"scope")
    summary=[]
    for c in CASES:
        settings={}
        for g in GRIDS:
            r=pairs[c,g]
            modes={}
            for m,p in r["reports"].items():
                modes[m]=dict(weighted_positive_ratio=p["weighted_positive_ratio"],
                              weighted_signed_ratio=p["weighted_signed_ratio"],
                              weighted_coarse_ratio=p["quadrature_coarse"]["weighted_positive_ratio"],
                              max_sampled_ratio=p["max_ratio"],refeeding=p["refeeding"],
                              cumulative_deficit=p["integrals"]["deficit"],
                              balance_relative=p["balance_relative"],max_gauge_residual=p["max_gauge_residual"],
                              motion=p["integrals"]["motion"],cutoff=p["integrals"]["cutoff"],
                              final_window=p["windows"][-1],center_final=p["center_final"])
            settings[g]=dict(Re_proxy=r["initial_Re_proxy"],energy_fraction=r["final_energy"]/r["initial_energy"],
                enstrophy_growth=r["max_sampled_enstrophy"]/r["initial_enstrophy"],
                vorticity_growth=r["max_sampled_vorticity"]/r["initial_peak_vorticity"],modes=modes)
        summary.append(dict(case=c,settings=settings))
    result=dict(scope=SCOPE,cases=len(rows),scenarios=len(CASES),comparisons=summary,
                statement="finite sampled periodic-domain results, no continuum certification, no infinite-time inference",
                universal_regularity="UNKNOWN")
    out.mkdir(parents=True,exist_ok=False)
    (out/"aggregate.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("NS_PHASE_LOCK03_PAIRED",json.dumps(result,sort_keys=True,allow_nan=False))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--aggregate",type=Path)
    p.add_argument("--case",choices=CASES,default="strong")
    p.add_argument("--grid",choices=GRIDS,default="base")
    a=p.parse_args()
    if a.aggregate:aggregate(a.aggregate,a.out);return
    r=Adversary(a.case,a.grid).run()
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("NS_PHASE_LOCK03_EMPIRICAL",json.dumps({k:v for k,v in r.items() if k!="full_series"},sort_keys=True,allow_nan=False))
if __name__=="__main__":main()
