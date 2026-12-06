#!/usr/bin/env python3
"""PHASE-LOCK02: non-resetting finite-box lifecycle diagnostics, not R3 proof."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from scipy.special import erf
from ns_phase_lock01_empirical import Solver, require

SCENARIOS={"m300":(-300,0),"m100":(-100,0),"p100":(100,0),
           "p300":(300,0),"pair_m":(-300,-200),"pair_p":(-300,200)}
GRIDS={"base":(48,2,1.),"space":(64,2,1.),
       "box":(72,3,1.),"time":(48,2,.5)}
END=.5
WINDOWS=(0.,.01,.05,.1,.25,.5)
PARENT={
 ("m300","base"):.5704342835903267,("m300","box"):.5692892656336851,
 ("m100","base"):.011242579261100618,("m100","box"):.011225522225331614,
 ("p100","base"):0.,("p100","box"):0.,
 ("p300","base"):0.,("p300","box"):0.}
SCOPE="T3_FINITE_BOX_EMPIRICAL_ONLY"

def integrate(rows,field):
    return float(np.trapezoid([r[field] for r in rows],[r["s"] for r in rows]))

class Lifecycle(Solver):
    def __init__(self,scenario,grid):
        amp,comp=SCENARIOS[scenario]
        n,half,self.dt_factor=GRIDS[grid]
        super().__init__(n,half,amp)
        self.scenario,self.grid,self.comp=scenario,grid,comp
        if comp:
            # Compact companion centered at (0.85,0,0), radius 0.8,
            # strain axis (1,1,1)/sqrt(3); both supports inside the box.
            X=(self.x-np.array([.85,0.,0.])[:,None,None,None])/.8
            q=np.sum(X*X,axis=0)
            b=np.maximum(1-q,0)**6
            db=-6*np.maximum(1-q,0)**5
            f=b+2*q*db/3
            g=-2*db/3
            axis=np.ones(3)/math.sqrt(3)
            MX=1.5*axis[:,None,None,None]*np.einsum("i,ijkl->jkl",axis,X)-.5*X
            h=np.sum(MX*X,axis=0)
            self.v=self.project(self.v+self.fft(comp*(f*MX+g*h*X)))
        # Fixed physical cutoff: C2 quintic on 1<r<1.5, equal 1 inside r=1.
        self.r=self.rad[self.ball]
        a=np.clip(2*(self.r-1),0,1)
        self.zeta=1-10*a**3+15*a**4-6*a**5
        ann=(self.r>1)&(self.r<1.5)
        self.dz=np.where(ann,2*(-30*a*a+60*a**3-30*a**4),0.)
        ddz=np.where(ann,4*(-60*a+180*a*a-120*a**3),0.)
        self.lapz=ddz+np.divide(2*self.dz,self.r,out=np.zeros_like(self.r),where=self.r>0)
        require(np.min(self.zeta)>=-1e-13,"cutoff nonnegative")
        self.zeta=np.clip(self.zeta,0,1)

    def diag(self,t):
        tau=1-t
        root=math.sqrt(tau)
        v,raw=self.state(self.v)
        divraw=1j*np.sum(self.k*raw,axis=0)
        bhat=-divraw*self.inv
        B=self.ifft(bhat)
        div_rel=float(np.linalg.norm(np.sum(self.k*self.v,axis=0))/(np.linalg.norm(self.k*self.v)+1e-300))
        pr_rel=float(np.linalg.norm(-self.k2*bhat-divraw)/(np.linalg.norm(divraw)+1e-300))
        require(div_rel<1e-10 and pr_rel<1e-10,"spectral divergence or Bernoulli Poisson identity")
        Bball=B[self.ball]
        avg=np.divide(np.bincount(self.bins,weights=Bball,minlength=15),self.count,
                      out=np.zeros(15),where=self.count>0)
        dev=Bball-avg[self.bins]
        vr=np.sum(v*self.unit,axis=0)[self.ball]
        speed2=np.sum(v*v,axis=0)
        local=speed2[self.ball]
        r=self.r/root
        W1=np.divide(erf(r/2),r,out=np.full_like(r,1/math.sqrt(math.pi)),where=r>0)
        W2=1/(2+r*r)
        dW1=np.divide(r*np.exp(-r*r/4)/math.sqrt(math.pi)-erf(r/2),r*r,
                      out=np.zeros_like(r),where=r>0)
        W=W1+W2
        dW=dW1-2*r/(2+r*r)**2
        damping=W2*(.25+(r*r-6)**2/(4*(r*r+2)**2))
        def mass(a):
            return float(self.dv*np.sum(a))
        H=mass(self.zeta*W*local)/(2*root)
        H2=mass(self.zeta*W2*local)/(2*root)
        D=mass(self.zeta*damping*local)/(2*root)
        R=mass(self.zeta*W2*vr*vr)/root
        A=root*mass(self.zeta*dW*dW*dev*dev/W2)
        F=mass(self.zeta*dW*dev*vr)
        rawF=mass(self.zeta*dW*Bball*vr)
        gamma=R/(2*H2) if H2>0 else 0.
        chi=max(F,0)/math.sqrt(R*A) if R*A>0 else 0.
        budget=gamma*chi*chi*A
        direct=max(F,0)**2/(2*H2) if H2>0 else 0.
        require(0<=gamma<=1+1e-12 and 0<=chi<=1+1e-12,"Cauchy bounds")
        require(abs(budget-direct)<=1e-10*max(1,abs(budget),abs(direct)),"phase identity")
        require(F<=H2/4+2*budget+1e-10*max(1,abs(F)),"Young bound")
        grad2=np.zeros_like(self.rad)
        for j in range(3):
            grad=self.ifft(1j*self.k[j]*self.v)
            grad2+=np.sum(grad*grad,axis=0)
        J=root*mass(self.zeta*W*grad2[self.ball])
        # Exact continuum localized identity H_s+J+D=rawF+C_cut:
        # cutoff transport + cutoff Laplacian and mixed-gradient terms.
        Ccut=mass(root*W*self.dz*Bball*vr+
                  .5*local*(2*dW*self.dz+root*W*self.lapz))
        vort=self.ifft(1j*self.cross(self.k,self.v))
        energy=.5*mass(speed2)
        enstrophy=.5*mass(np.sum(vort*vort,axis=0))
        result=dict(t=float(t),s=-math.log(tau),energy=energy,enstrophy=enstrophy,
                    max_vorticity=float(np.sqrt(np.max(np.sum(vort*vort,axis=0)))),
                    H=H,H2=H2,J=J,D=D,gamma=gamma,chi=chi,A=A,F=F,raw_F=rawF,
                    phase_budget=budget,cutoff=Ccut,deficit=J+D-rawF,
                    pressure_centering_error=rawF-F,divergence_relative=div_rel,
                    bernoulli_poisson_relative=pr_rel)
        require(all(math.isfinite(x) for x in result.values()),"finite diagnostic")
        return result

    def lifecycle(self):
        # Reproduce original output grid through t=.01; never reset field at a checkpoint.
        prefix_targets=np.linspace(0,.01,9)
        targets=list(prefix_targets)+[j/200 for j in range(3,101)]
        require(targets[-1]==END and all(b>a for a,b in zip(targets,targets[1:])),"time schedule")
        t=0.; steps=0
        rows=[self.diag(t)]
        parent_prefix=[self.diagnostic(t)] if (self.scenario,self.grid) in PARENT else []
        for target in targets[1:]:
            cap=(.0005 if target<=.01000000000001 else .0025)*self.dt_factor
            while t<target-1e-14:
                vmax=float(np.sqrt(np.max(np.sum(self.ifft(self.v)**2,axis=0))))
                dt=min(cap,.15*self.dt_factor*self.dx/max(vmax,1e-12),target-t)
                require(dt>0 and math.isfinite(dt),"time step")
                self.step(dt);t+=dt;steps+=1
                require(steps<20000,"bounded computational budget")
            rows.append(self.diag(float(target)))
            if (self.scenario,self.grid) in PARENT and target<=.01000000000001:
                parent_prefix.append(self.diagnostic(float(target)))
        ref=None
        if parent_prefix:
            actual=integrate(parent_prefix,"phase_budget")
            expected=PARENT[self.scenario,self.grid]
            ref=dict(parent_run=47324767839,expected=expected,observed=actual,
                     absolute_difference=abs(actual-expected),
                     relative_difference=abs(actual-expected)/max(abs(expected),1e-12),
                     prefix_matches=abs(actual-expected)<=1e-9+1e-6*abs(expected))
        windows=[]
        for a,b in zip(WINDOWS,WINDOWS[1:]):
            rr=[r for r in rows if a-1e-13<=r["t"]<=b+1e-13]
            require(len(rr)>=2 and abs(rr[0]["t"]-a)<1e-12 and abs(rr[-1]["t"]-b)<1e-12,"window endpoints")
            v={key:integrate(rr,key) for key in ("phase_budget","F","raw_F","J","D","cutoff","deficit")}
            h_change=rr[-1]["H"]-rr[0]["H"]
            residual=h_change+v["deficit"]-v["cutoff"]
            denom=abs(h_change)+abs(v["J"])+abs(v["D"])+abs(v["raw_F"])+abs(v["cutoff"])
            windows.append(dict(t0=a,t1=b,**v,H_change=h_change,balance_residual=residual,
                                balance_relative=abs(residual)/max(denom,1e-15),
                                min_sampled_deficit=min(r["deficit"] for r in rr),
                                max_sampled_F=max(r["F"] for r in rr)))
        peak=max(abs(r["F"]) for r in rows)
        tol=max(1e-12,1e-6*peak)
        signs=[1 if r["F"]>tol else -1 if r["F"]<-tol else 0 for r in rows]
        seen_pos=False;gap=False;reentry=[]
        for r,sign in zip(rows,signs):
            if sign==1:
                if seen_pos and gap:reentry.append(r["t"])
                seen_pos=True;gap=False
            elif seen_pos:gap=True
        positive_after_nonpositive=[rows[i]["t"] for i in range(1,len(rows))
                                     if signs[i]==1 and signs[i-1]<=0]
        cumulative={k:integrate(rows,k) for k in ("phase_budget","F","raw_F","J","D","cutoff","deficit")}
        Hchange=rows[-1]["H"]-rows[0]["H"]
        residual=Hchange+cumulative["deficit"]-cumulative["cutoff"]
        report=dict(scope=SCOPE,scenario=self.scenario,grid=self.grid,n=self.n,halfwidth=self.half,
                    dx=self.dx,dt_factor=self.dt_factor,amplitude=self.amp,companion_amplitude=self.comp,
                    viscosity=1,forcing="zero",t_end=END,T_similarity=1,steps=steps,
                    samples=len(rows),prefix_parent_replay=ref,cumulative=cumulative,
                    windows=windows,H_change=Hchange,balance_residual=residual,
                    sampled_refeeding_times=reentry,sampled_positive_after_nonpositive=positive_after_nonpositive,
                    flux_sign_tolerance=tol,max_energy_increase=max(0.,max(b["energy"]-a["energy"] for a,b in zip(rows,rows[1:]))),
                    energy_initial=rows[0]["energy"],energy_final=rows[-1]["energy"],
                    max_sampled_vorticity=max(r["max_vorticity"] for r in rows),
                    max_sampled_centering_error=max(abs(r["pressure_centering_error"]) for r in rows),
                    final_chi=rows[-1]["chi"],universal_regularity="UNKNOWN",
                    full_series=rows)
        return report

def aggregate(root,out):
    rows=[json.loads(p.read_text()) for p in root.rglob("summary.json")]
    pairs={(r["scenario"],r["grid"]):r for r in rows}
    expected={(sc,g) for sc in SCENARIOS for g in GRIDS}
    require(set(pairs)==expected and len(rows)==len(expected),"complete distinct matrix")
    require(all(r["scope"]==SCOPE and r["universal_regularity"]=="UNKNOWN" and
                r["t_end"]==END for r in rows),"scope and horizon")
    comparisons=[]
    for sc in SCENARIOS:
        d={g:pairs[sc,g] for g in GRIDS}
        vals={}
        for field in ("phase_budget","F","raw_F","J","D","cutoff","deficit"):
            v={g:d[g]["cumulative"][field] for g in GRIDS}
            vals[field]=dict(values=v,difference_from_base={g:v[g]-v["base"] for g in GRIDS if g!="base"})
        comparisons.append(dict(scenario=sc,integrals=vals,
              prefix={g:d[g]["prefix_parent_replay"] for g in GRIDS},
              refeeding_times={g:d[g]["sampled_refeeding_times"] for g in GRIDS},
              positive_after_nonpositive={g:d[g]["sampled_positive_after_nonpositive"] for g in GRIDS},
              window_results={g:d[g]["windows"] for g in GRIDS},
              balance_residual={g:d[g]["balance_residual"] for g in GRIDS},
              final_chi={g:d[g]["final_chi"] for g in GRIDS},
              energy_fraction={g:d[g]["energy_final"]/d[g]["energy_initial"] for g in GRIDS}))
    result=dict(scope=SCOPE,cases=len(rows),scenarios=len(SCENARIOS),comparisons=comparisons,
                prefix_checks=[dict(scenario=r["scenario"],grid=r["grid"],**r["prefix_parent_replay"])
                               for r in rows if r["prefix_parent_replay"] is not None],
                statement="finite sampled periodic-domain trajectories; no convergence certificate, no R3 or infinite-time inference",
                universal_regularity="UNKNOWN")
    out.mkdir(parents=True,exist_ok=False)
    (out/"aggregate.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    compact=[]
    for c in comparisons:
        compact.append(dict(scenario=c["scenario"],
             phase=c["integrals"]["phase_budget"],deficit=c["integrals"]["deficit"],
             cutoff=c["integrals"]["cutoff"],refeeding=c["refeeding_times"],
             balance=c["balance_residual"],final_chi=c["final_chi"],
             energy_fraction=c["energy_fraction"],
             final_window={g:dict(phase_budget=w[-1]["phase_budget"],deficit=w[-1]["deficit"],
                                  cutoff=w[-1]["cutoff"],balance_relative=w[-1]["balance_relative"])
                           for g,w in c["window_results"].items()}))
    print("NS_PHASE_LOCK02_PAIRED",json.dumps(dict(cases=len(rows),prefix_checks=result["prefix_checks"],
                  comparisons=compact,scope=SCOPE,universal_regularity="UNKNOWN"),sort_keys=True,allow_nan=False))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--aggregate",type=Path)
    p.add_argument("--scenario",choices=SCENARIOS,default="m300")
    p.add_argument("--grid",choices=GRIDS,default="base")
    a=p.parse_args()
    if a.aggregate:aggregate(a.aggregate,a.out);return
    r=Lifecycle(a.scenario,a.grid).lifecycle()
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("NS_PHASE_LOCK02_EMPIRICAL",json.dumps({k:v for k,v in r.items() if k!="full_series"},
                                                sort_keys=True,allow_nan=False))
if __name__=="__main__":main()
