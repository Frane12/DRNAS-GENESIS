"""MINIMAL05: alias-free polynomial budgets and sampled critical middle-strain test."""
import argparse, json
from pathlib import Path
import numpy as np

def run(n,seed,nu,dt,T):
    k=np.stack(np.meshgrid(*([np.fft.fftfreq(n)*n]*3),indexing="ij"))
    k2=np.sum(k*k,axis=0); safe=np.where(k2==0,1,k2)
    mask=np.all(np.abs(k)<n/3,axis=0)&(k2>0)
    axes=(1,2,3)
    def fft(x): return np.fft.fftn(x,axes=axes,norm="forward")
    def phys(x): return np.fft.ifftn(x,axes=(-3,-2,-1),norm="forward").real
    def proj(x): return (x-k*np.sum(k*x,axis=0)/safe)*mask
    def curl(x): return 1j*np.cross(k,x,axisa=0,axisb=0,axisc=0)
    def inner(x,y): return float(np.vdot(x,y).real)
    def nl(x): return proj(fft(np.cross(phys(x),phys(curl(x)),axisa=0,axisb=0,axisc=0)))
    def rhs(x): return nl(x)-nu*k2*x
    rng=np.random.default_rng(abs(seed))
    # Common Fourier initial condition across spatial refinements, base grid 24.
    base=np.fft.fftn(rng.normal(size=(3,24,24,24)),axes=axes,norm="forward")
    idx=(np.fft.fftfreq(n)*n).round().astype(int)%24
    u=proj(base[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]*np.exp(-k2/25)*np.all(np.abs(k)<8,axis=0))
    u*=np.sqrt(2/inner(u,u))*(-1 if seed<0 else 1)
    cuts=[2,4,6]
    rows=[]
    def diagnostic(t,u):
        N=nl(u); du=N-nu*k2*u; om=curl(u); dom=curl(du); E=inner(u,u)/2; Z=inner(om,om)/2
        # Independently compute physical vortex stretching.
        up=np.stack([phys(1j*k[j]*u) for j in range(3)])
        w=phys(om); stretch=float(np.mean(np.sum(w*np.einsum("jixyz,jxyz->ixyz",up,w),axis=0)))
        Q=inner(om,k2*om)
        adv=fft(np.einsum("jxyz,jixyz->ixyz",phys(u),up))*mask
        phat=1j*np.sum(k*adv,axis=0)/safe
        d={"t":t,"E":E,"Z":Z,"energy_defect":inner(u,du)+2*nu*Z,"enstrophy_defect":inner(om,dom)-stretch+nu*Q,"divergence":float(np.max(np.abs(np.sum(k*u,axis=0)))),"cuts":[]}
        for K in cuts:
            H=k2>=K*K; wH=om*H; ZH=inner(wH,wH)/2
            NK=inner(wH,curl(N)); DK=nu*inner(wH,k2*wH)
            W=np.clip((k2/K**2-1)/3,0,1); q=inner(u,W*u)/(2*E)
            J=inner(W*u,N); D=nu*(inner(W*u,k2*u)-q*inner(u,k2*u))/E
            dq=(inner(W*u,du)-q*inner(u,du))/E
            uh=u*H; duh=du*H
            G=np.stack([phys(1j*k[j]*uh) for j in range(3)])
            Gt=np.stack([phys(1j*k[j]*duh) for j in range(3)])
            S=(G+G.swapaxes(0,1))/2; St=(Gt+Gt.swapaxes(0,1))/2
            wh=phys(wH); wht=phys(curl(duh))
            P3=float(np.mean(np.sum(wh*np.einsum("ijxyz,jxyz->ixyz",S,wh),axis=0)))
            P3t=float(np.mean(np.sum(2*wht*np.einsum("ijxyz,jxyz->ixyz",S,wh)+wh*np.einsum("ijxyz,jxyz->ixyz",St,wh),axis=0)))
            lam,ev=np.linalg.eigh(np.moveaxis(S,(0,1),(-2,-1)))
            # All matrix gradients use (derivative index, component index).
            def sym(A): return (A+A.swapaxes(0,1))/2
            def mm(A,B): return np.einsum("ijxyz,jkxyz->ikxyz",A,B)
            def grad(a): return np.stack([phys(1j*k[j]*a) for j in range(3)])
            def gradS(a): return sym(grad(a))
            Om=(G-G.swapaxes(0,1))/2
            advS=sum(phys(uh)[j]*gradS(1j*k[j]*uh) for j in range(3))
            selfterm=-mm(S,S)-mm(Om,Om)
            pressure=np.stack([np.stack([phys(k[i]*k[j]*phat*H) for j in range(3)]) for i in range(3)])
            visc=gradS(-nu*k2*uh)
            # Gradient of raw ww advection evaluated by product rule (no FFT
            # differentiation of aliased unprojected products).
            fterm=mm(G,G); fterm=sym(fterm)+advS-gradS(adv*H)
            residual=St+advS-selfterm-pressure-visc-fterm
            terms={"self":selfterm,"pressure":pressure,"viscosity":visc,"inter_scale":fterm,"transport":-advS}
            # Derivative of the global cubic invariant. Explicit transport
            # term retained on base collocation grid (quartic alias possible).
            S2=mm(S,S)
            def cubic(A): return float(-4*np.mean(np.einsum("ijxyz,jixyz->xyz",S2,A)))
            base_budget={name:cubic(A) for name,A in terms.items()}
            # Active modes satisfy |k_i|<n/3; m>4*max_mode integrates
            # every polynomial through degree four without aliasing.
            def padded_budget(m):
                maxmode=int(np.max(np.abs(k[:,mask])))
                assert m>4*maxmode
                ix=(np.fft.fftfreq(n)*n).round().astype(int)%m
                def pp(a):
                    z=np.zeros(a.shape[:-3]+(m,m,m),dtype=complex)
                    z[...,ix[:,None,None],ix[None,:,None],ix[None,None,:]]=a
                    return np.fft.ifftn(z,axes=(-3,-2,-1),norm="forward").real
                def pg(a): return np.stack([pp(1j*k[j]*a) for j in range(3)])
                g=pg(uh); sp=sym(g); op=(g-g.swapaxes(0,1))/2
                s2=mm(sp,sp)
                def cv(a): return float(-4*np.mean(np.einsum("ijxyz,jixyz->xyz",s2,a)))
                wp=pp(uh)
                tr=sum(wp[j]*sym(pg(1j*k[j]*uh)) for j in range(3))
                return {"self":cv(-mm(sp,sp)-mm(op,op)),
                        "pressure":cv(np.stack([np.stack([pp(k[i]*k[j]*phat*H) for j in range(3)]) for i in range(3)])),
                        "viscosity":cv(sym(pg(-nu*k2*uh))),
                        "inter_scale":cv(sym(mm(g,g))+tr-sym(pg(adv*H))),
                        "transport":cv(-tr)}
            budget=padded_budget(3*n//2)
            quadcheck=max(abs(budget[key]-v) for key,v in padded_budget(2*n).items()) if t==0 else None
            alias_delta=max(abs(budget[key]-base_budget[key]) for key in budget)
            lam2=lam[...,1]
            excess=np.maximum(lam2-.5*nu*K*K,0)
            s_norm2=np.sum(S*S,axis=(0,1))
            threshold_rhs=.5*DK+2*float(np.mean(excess*s_norm2))
            crit={"sampled_threshold_rhs":threshold_rhs,
                  "sampled_threshold_slack":threshold_rhs-P3,
                  "excess_L3_sq":float(np.mean(excess**3)**(2/3)),
                  "lambda_crit":nu*K*K,
                  "fraction_above_crit":float(np.mean(lam2>nu*K*K))}
            
            e2=np.moveaxis(ev[...,1],-1,0)
            def eigen(A): return np.einsum("ixyz,ijxyz,jxyz->xyz",e2,A,e2)
            gap=np.minimum(lam[...,1]-lam[...,0],lam[...,2]-lam[...,1])
            good=gap>1e-8
            edirect=eigen(St+advS)
            epieces={name:eigen(A) for name,A in terms.items() if name!="transport"}
            eres=edirect-sum(epieces.values())
            eigstat={name:{"mean":float(np.mean(x[good])) if np.any(good) else None,"positive_fraction":float(np.mean(x[good]>0)) if np.any(good) else None} for name,x in epieces.items()}
            geom={"strain_residual":float(np.max(np.abs(residual))),"rhs_advection_residual":float(np.max(np.abs(N+proj(adv)))),"cubic_derivative_defect":abs(cubic(St)-P3t),"cubic_budget_defect":abs(sum(budget.values())-P3t),"cubic_budget":budget,"alias_delta":alias_delta,"quadcheck":quadcheck,"critical_strain":crit,"eigen_residual":float(np.max(np.abs(eres[good]))) if np.any(good) else 0.0,"simple_fraction":float(np.mean(good)),"eigen_terms":eigstat}
            
            g=4*(-lam[...,0])*lam[...,1]*lam[...,2]
            gp=float(np.mean(np.maximum(g,0))); gm=float(np.mean(np.maximum(-g,0)))
            cap=gp+gm; R3=P3-DK
            gamma=(gp-gm)/cap if cap>0 else None
            threshold=DK/cap if cap>0 else None
            Rt=P3t-2*nu*inner(wH,k2*curl(duh))
            # Uniform low-band bound M <= sqrt(2 E0 sum_{low}|k|^2), E0=1.
            M=float(np.sqrt(2*np.sum(k2[~H])))
            mixed=stretch-P3
            d["cuts"].append({"geometry":geom,"P3":P3,"P3t":P3t,"Gplus":gp,"Gminus":gm,"C":cap,"gamma":gamma,"threshold":threshold,"R3":R3,"R3t":Rt,"betchov_defect":P3-gp+gm,"mixed":mixed,"mixed_slack":6*M*Z-abs(mixed),"M":M,"K":K,"ZH":ZH,"N":NK,"D":DK,"R":NK-DK,"q":q,"qdot":dq,"q_balance_defect":dq-J/E+D,"viscous_q":D})
        return d
    steps=round(T/dt)
    for i in range(steps+1):
        rows.append(diagnostic(i*dt,u))
        if i==steps: break
        a=rhs(u); b=rhs(u+dt*a/2); c=rhs(u+dt*b/2); d=rhs(u+dt*c)
        u=proj(u+dt*(a+2*b+2*c+d)/6)
    result={"scope":"T3_GALERKIN_SAMPLED_ONLY","n":n,"seed":seed,"nu":nu,"dt":dt,"T":steps*dt,"max_energy_defect":max(abs(r["energy_defect"]) for r in rows),"max_enstrophy_defect":max(abs(r["enstrophy_defect"]) for r in rows),"max_divergence":max(r["divergence"] for r in rows),"cuts":[]}
    for j,K in enumerate(cuts):
        a=[r["cuts"][j] for r in rows]; R=np.array([r["R"] for r in a]); prefix=np.r_[0,np.cumsum(dt*(R[1:]+R[:-1])/2)]
        result["cuts"].append({"K":K,"max_signed_prefix":float(max(prefix)),"positive_budget":float(np.trapezoid(np.maximum(R,0),dx=dt)),"max_prefix_quadrature_defect":float(np.max(np.abs(prefix-(np.array([r["ZH"] for r in a])-a[0]["ZH"])))),"max_q_balance_defect":max(abs(r["q_balance_defect"]) for r in a),"min_viscous_q":min(r["viscous_q"] for r in a)})
    for j,K in enumerate(cuts):
        a=[r["cuts"][j] for r in rows]; R=np.array([r["R3"] for r in a]); prefix=np.r_[0,np.cumsum(dt*(R[1:]+R[:-1])/2)]
        result["cuts"][j].update({"max_betchov_defect":max(abs(c["betchov_defect"]) for c in a),"min_mixed_slack":min(c["mixed_slack"] for c in a),"max_signed_HHH_prefix":float(max(prefix)),"positive_HHH_budget":float(np.trapezoid(np.maximum(R,0),dx=dt)),"Gplus_integral":float(np.trapezoid([c["Gplus"] for c in a],dx=dt)),"Gminus_integral":float(np.trapezoid([c["Gminus"] for c in a],dx=dt)),"max_gamma":max((c["gamma"] for c in a if c["gamma"] is not None),default=None),"turns":[{"t0":rows[i]["t"],"t1":rows[i+1]["t"],"R3t0":a[i]["R3t"],"R3t1":a[i+1]["R3t"]} for i in range(len(a)-1) if R[i]>0 and R[i+1]<=0]})
    for j,K in enumerate(cuts):
        a=[r["cuts"][j]["geometry"] for r in rows]
        metrics={key:max(x[key] for x in a) for key in ["strain_residual","rhs_advection_residual","cubic_derivative_defect","cubic_budget_defect","eigen_residual"]}
        metrics["min_simple_fraction"]=min(x["simple_fraction"] for x in a)
        metrics["signed_cubic_budget_integrals"]={key:float(np.trapezoid([x["cubic_budget"][key] for x in a],dx=dt)) for key in a[0]["cubic_budget"]}
        metrics["eigen_term_positive_fraction_range"]={key:[min(vals),max(vals)] if vals else None for key in a[0]["eigen_terms"] for vals in [[x["eigen_terms"][key]["positive_fraction"] for x in a if x["eigen_terms"][key]["positive_fraction"] is not None]]}
        metrics["max_base_alias_delta"]=max(x["alias_delta"] for x in a)
        metrics["initial_pad_agreement"]=a[0]["quadcheck"]
        metrics["max_padded_transport"]=max(abs(x["cubic_budget"]["transport"]) for x in a)
        metrics["critical_strain_sampled_min_slack"]=min(x["critical_strain"]["sampled_threshold_slack"] for x in a)
        metrics["critical_excess_L3_sq_time"]=float(np.trapezoid([x["critical_strain"]["excess_L3_sq"] for x in a],dx=dt))
        b=metrics["signed_cubic_budget_integrals"]
        metrics["theta"]=-(b["pressure"]+b["viscosity"]+b["inter_scale"])/b["self"] if b["self"]>0 else None
        assert metrics["initial_pad_agreement"]<1e-7 and metrics["max_padded_transport"]<1e-7,metrics
        assert metrics["critical_strain_sampled_min_slack"]>=-1e-9,metrics
        result["cuts"][j]["strain_audit"]=metrics
        assert max(metrics[key] for key in ["strain_residual","rhs_advection_residual","cubic_derivative_defect","cubic_budget_defect","eigen_residual"])<1e-7,metrics
    assert all(c["max_betchov_defect"]<1e-8 and c["min_mixed_slack"]>=-1e-10 for c in result["cuts"])
    assert result["max_energy_defect"]<1e-9 and result["max_enstrophy_defect"]<1e-8 and result["max_divergence"]<1e-10
    assert all(c["max_q_balance_defect"]<1e-9 and c["min_viscous_q"]>=-1e-12 for c in result["cuts"])
    return result,rows

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k,t in [("n",int),("seed",int),("nu",float),("dt",float),("T",float)]: p.add_argument("--"+k,type=t,required=True)
    p.add_argument("--out",required=True); a=p.parse_args()
    result,rows=run(a.n,a.seed,a.nu,a.dt,a.T)
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    (out/"summary.json").write_text(json.dumps(result,indent=2))
    (out/"trace.json").write_text(json.dumps(rows,indent=2))
    print(json.dumps(result,indent=2))
