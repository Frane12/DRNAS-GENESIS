"""MINIMAL06: spectral-gap memory and signed HHH source, sampled periodic Galerkin."""
import argparse, json
from pathlib import Path
import numpy as np

def run(n,seed,nu,dt,T):
    k=np.stack(np.meshgrid(*([np.fft.fftfreq(n)*n]*3),indexing="ij"))
    k2=np.sum(k*k,axis=0); safe=np.where(k2==0,1,k2)
    mask=np.all(np.abs(k)<n/3,axis=0)&(k2>0)
    axes=(1,2,3)
    def fft(x): return np.fft.fftn(x,axes=axes,norm="forward")
    def phys(x): return np.fft.ifftn(x,axes=axes,norm="forward").real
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
    cuts=[2,4,6,8]
    rows=[]
    def diagnostic(t,u):
        N=nl(u); du=N-nu*k2*u; om=curl(u); dom=curl(du); E=inner(u,u)/2; Z=inner(om,om)/2
        # Independently compute physical vortex stretching.
        up=np.stack([phys(1j*k[j]*u) for j in range(3)])
        w=phys(om); stretch=float(np.mean(np.sum(w*np.einsum("jixyz,jxyz->ixyz",up,w),axis=0)))
        Q=inner(om,k2*om)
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
            lam=np.linalg.eigvalsh(np.moveaxis(S,(0,1),(-2,-1)))
            g=4*(-lam[...,0])*lam[...,1]*lam[...,2]
            gp=float(np.mean(np.maximum(g,0))); gm=float(np.mean(np.maximum(-g,0)))
            cap=gp+gm; R3=P3-DK
            gamma=(gp-gm)/cap if cap>0 else None
            threshold=DK/cap if cap>0 else None
            Rt=P3t-2*nu*inner(wH,k2*curl(duh))
            # Uniform low-band bound M <= sqrt(2 E0 sum_{low}|k|^2), E0=1.
            M=float(np.sqrt(2*np.sum(k2[~H])))
            mixed=stretch-P3
            d["cuts"].append({"Dlow":nu*Q-DK,"P3":P3,"P3t":P3t,"Gplus":gp,"Gminus":gm,"C":cap,"gamma":gamma,"threshold":threshold,"R3":R3,"R3t":Rt,"betchov_defect":P3-gp+gm,"mixed":mixed,"mixed_slack":6*M*Z-abs(mixed),"M":M,"K":K,"ZH":ZH,"N":NK,"D":DK,"R":NK-DK,"q":q,"qdot":dq,"q_balance_defect":dq-J/E+D,"viscous_q":D})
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
    # Exact convolution for piecewise-linear sampled source on each time cell;
    # neither interpolation nor the trajectories are interval-certified.
    def weights(mu):
        x=mu*dt
        decay=np.exp(-x)
        total=-np.expm1(-x)/mu
        right=dt*(x+np.expm1(-x))/(x*x)
        return decay,total-right,right
    Z=np.array([r["Z"] for r in rows])
    for j,K in enumerate(cuts):
        a=[r["cuts"][j] for r in rows]
        R=np.array([c["R3"] for c in a]); Rd=np.array([c["R3t"] for c in a])
        ZH=np.array([c["ZH"] for c in a]); ZL=Z-ZH
        mixed=np.array([c["mixed"] for c in a])
        DL=np.array([c["Dlow"] for c in a])
        D=np.array([c["D"] for c in a])
        mu=2*nu*K*K
        # The genuine spectral gap is in Z, not in the auxiliary R identity.
        S=R+mu*ZH
        F=S+mixed+mu*ZL-DL
        assert np.min(D-mu*ZH)>-1e-9
        decay,left,right=weights(mu)
        def replay(initial,f):
            out=np.empty_like(f); out[0]=initial
            for i in range(len(f)-1):
                out[i+1]=decay*out[i]+left*f[i]+right*f[i+1]
            return out
        r_replay=replay(R[0],Rd+mu*R)
        z_replay=replay(Z[0],F)
        # Exact prefix of PL approximation to R (comparison only).
        prefix=np.r_[0,np.cumsum(dt*(R[1:]+R[:-1])/2)]
        prefix_replay=np.r_[0,np.cumsum(dt*(r_replay[1:]+r_replay[:-1])/2)]
        # Evaluate all sampled endpoint windows of at most 1/mu.
        ell=min(steps,max(0,int(np.floor(1/(mu*dt)+1e-12))))
        signed=positive=window_defect=0.0
        count=full=0
        for i in range(steps):
            z=Z[i]; s0=p0=0.0
            for h in range(i+1,min(i+ell,steps)+1):
                z=decay*z+left*F[h-1]+right*F[h]
                s0=decay*s0+left*S[h-1]+right*S[h]
                p0=decay*p0+left*max(S[h-1],0)+right*max(S[h],0)
                signed=max(signed,s0); positive=max(positive,p0)
                window_defect=max(window_defect,abs(z-Z[h]))
                count+=1
                if h-i==ell and ell*dt>=.95/mu: full+=1
        # Discrete-window envelope with exact PL quadrature and sampled mixed
        # integral. For an actual theorem, all continuous windows are required.
        Bmixed=float(np.trapezoid(np.abs(mixed),dx=dt))
        h=ell*dt
        envelope=float(Z[0]+K*K*rows[0]["E"]+Bmixed+signed/(-np.expm1(-mu*h))) if ell else None
        result["cuts"][j]["memory"]={
            "mu":mu,"tau":1/mu,"window_length":h,"sampled_windows":count,
            "near_full_viscous_windows":full,"signed_source_window_max":signed,
            "positive_endpoint_source_window_max":positive,
            "max_R_replay_defect":float(np.max(np.abs(r_replay-R))),
            "max_R_prefix_replay_defect":float(np.max(np.abs(prefix_replay-prefix))),
            "max_Z_replay_defect":float(np.max(np.abs(z_replay-Z))),
            "max_Z_window_defect":window_defect,
            "sampled_mixed_abs_integral":Bmixed,"sampled_envelope":envelope,
            "observed_max_Z":float(max(Z)),"min_spectral_dissipation_reserve":float(min(D-mu*ZH))}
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
