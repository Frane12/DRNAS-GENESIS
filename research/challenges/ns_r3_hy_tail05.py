#!/usr/bin/env python3
"""HY-TAIL05 lifecycle ledger: exact conditional R3 occupation + T3 diagnostics."""
from fractions import Fraction as F
import argparse, json, math
from pathlib import Path

def require(ok,msg):
    if not ok: raise ValueError(msg)

def weighted_clock_bound(nu,k0,T,budgets):
    """Finite dyadic-layer occupation bound from signed tail energy balances.

    budgets[j] is a certified upper bound of
    E_{>k_j}(0)-E_{>k_j}(T)+int_0^T Pi_{>k_j} dt (NONNEGATIVE).
    A finite list bounds only the corresponding truncated absorption scale.
    """
    nu,k0,T=map(F,(nu,k0,T))
    require(nu>0 and k0>0 and T>=0,"domain")
    require(bool(budgets),"missing tail budgets")
    total=T
    for j,b in enumerate(budgets):
        b=F(b)
        require(b>=0,"negative dissipation budget")
        k=k0*2**j
        w0=F(2)**((5*j+1)//2)
        w1=F(2)**((5*(j+1)+1)//2)
        total+=(w1-w0)*min(T,b/(800*nu**3*k))
    return total # upper for int (truncated k_abs/k0)^(5/2) dt

def exact():
    # Synthetic dyadic occupancy controls: m = least absorbing index.
    # A finite model checks layer cake and the bound, never PDE dynamics.
    n=0
    for nu in (F(1,4),F(1),F(4)):
        for k0 in (F(1,2),F(1),F(8)):
            for scale in (F(1,7),F(1),F(3)):
                for levels in ((0,1,2,3),(3,2,1,0),(0,3,0,3),(2,2,2,2),(4,1,4,0)):
                    durations=[scale*F(i+1,10) for i in range(len(levels))]
                    T=sum(durations); N=4
                    budgets=[]
                    for j in range(N):
                        active=sum(d for d,m in zip(durations,levels) if m>j)
                        budgets.append(800*nu**3*k0*2**j*active)
                    direct=sum(d*F(2)**((5*min(m,N)+1)//2) for d,m in zip(durations,levels))
                    assert weighted_clock_bound(nu,k0,T,budgets)==direct
                    assert weighted_clock_bound(nu,k0,T,[2*b for b in budgets])>=direct
                    n+=1
    # Finite prefix counter-controls: many short episodes do not imply convergence.
    # w_j ~ 2^(5j/2); budgets proportional to 2^(-a*j) give convergence only a>3/2.
    safe=[F(1,2**(2*j)) for j in range(32)]
    bad=[F(1,2**j) for j in range(32)]
    assert weighted_clock_bound(1,1,1,safe)<2
    assert weighted_clock_bound(1,1,1,bad)>100
    rejected=0
    for args in ((0,1,1,[1]),(1,0,1,[1]),(1,1,-1,[1]),(1,1,1,[]),(1,1,1,[-1])):
        try:weighted_clock_bound(*args)
        except ValueError:rejected+=1
        else:raise AssertionError("invalid ledger accepted")
    print("HY_TAIL05_EXACT",json.dumps(dict(status="PASS",layer_cake_fixtures=n,negative_controls=rejected,
          scope="CONDITIONAL_R3_ARITHMETIC_ONLY",continuous_R3_source="NOT_RUN",
          universal_regularity="UNKNOWN")),flush=True)

def lifecycles(rows,fixed,nu,E0):
    """Sampled episode brackets; independent RK4 stage budgets on every step."""
    out={}
    Z0=rows[0]["Z"]
    for i,k in enumerate(fixed):
        r=[x["k_rows"][i] for x in rows]
        t=[x["t"] for x in rows]
        b=[x["integrated_tail_budgets"] for x in rows]
        def delta(a,c): return [b[c][j][i]-b[a][j][i] for j in range(4)]
        eerr=zerr=0.
        for j in range(1,len(rows)):
            ef,ed,hf,hd=delta(0,j)
            eerr=max(eerr,abs(r[j]["E_tail"]-r[0]["E_tail"]-ef+ed)/E0)
            zerr=max(zerr,abs(r[j]["H"]-r[0]["H"]-hf+hd)/max(1.,Z0))
        episodes=[]; start=0 if r[0]["gate_proxy_ratio"]>1 else None
        for j in range(1,len(rows)):
            was=r[j-1]["gate_proxy_ratio"]>1; now=r[j]["gate_proxy_ratio"]>1
            if now and not was: start=j
            if was and not now:
                require(start is not None,"missing episode start")
                a=max(0,start-1)
                ef,ed,hf,hd=delta(a,j)
                episodes.append(dict(start_bracket=[t[a],t[start]],return_bracket=[t[j-1],t[j]],
                    sampled_peak=max(x["gate_proxy_ratio"] for x in r[start:j]),
                    bracket_duration=t[j]-t[a],energy_flux=ef,energy_diss=ed,enstrophy_flux=hf,enstrophy_diss=hd))
                start=None
        if start is not None:
            a=max(0,start-1);j=len(rows)-1
            ef,ed,hf,hd=delta(a,j)
            episodes.append(dict(start_bracket=[t[a],t[start]],return_bracket=None,
                sampled_peak=max(x["gate_proxy_ratio"] for x in r[start:]),
                bracket_duration=t[j]-t[a],energy_flux=ef,energy_diss=ed,enstrophy_flux=hf,enstrophy_diss=hd))
        ef,ed,hf,hd=delta(0,len(rows)-1)
        # Numerical estimate of full-interval occupation bound, NOT rigorous crossing certification.
        out[str(k)]=dict(episodes=episodes,closed=sum(x["return_bracket"] is not None for x in episodes),
            open=sum(x["return_bracket"] is None for x in episodes),
            energy_flux=ef,energy_diss=ed,enstrophy_flux=hf,enstrophy_diss=hd,
            occupancy_time_upper_proxy=ed/(800*nu**3*k),
            energy_balance_error=eerr,enstrophy_balance_error=zerr)
    return out

def numeric(n,L,nu,E0,T,dtmax,profile,output,samples):
    import numpy as np
    dx=L/n; vol=L**3
    k=2*np.pi*np.fft.fftfreq(n,dx)
    K=np.array(np.meshgrid(k,k,k,indexing="ij"))
    k2=np.sum(K*K,axis=0); safe=np.where(k2==0,1,k2)
    mask=np.all(np.abs(K)<(2*np.pi/L)*(n/3),axis=0)
    norm=vol/n**6
    def fft(v): return np.fft.fftn(v,axes=(1,2,3))
    def inv(v): return np.fft.ifftn(v,axes=(1,2,3)).real
    def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def proj(v): return (v-K*np.sum(K*v,axis=0)/safe)*mask
    def curl(v): return 1j*cross(K,v)
    def nonlin(v): return proj(fft(cross(inv(v),inv(curl(v)))))
    def rhs(v): return nonlin(v)-nu*k2*v
    if profile=="gaussian":
        x,y,z=K
        # Exact Fourier coefficients of the periodic sum of the PDF vector potential.
        pot=np.array([y*y/4-.5-1j*z,.5*x*(z-y),.5-z*z/4],dtype=complex)
        pot*=np.exp(-k2/4)
        v=proj(curl(pot))
    else:
        x=np.arange(n)*2*np.pi/n; X,Y,Z=np.meshgrid(x,x,x,indexing="ij")
        v=proj(fft(np.array([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),np.zeros_like(X)])))
    def energy(v): return .5*norm*np.sum(abs(v)**2)
    v*=np.sqrt(E0/energy(v))
    # A periodic volume integral, NOT an R3 certificate or R3 energy.
    pairs=((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))
    fixed=[2.**j for j in range(-2,10) if 2.**j>=2*np.pi/L and 2.**j<(2*np.pi/L)*n/3]
    require(bool(fixed),"no resolved cutoff")
    sels=np.array([k2>kk**2 for kk in fixed])
    # Use the same projected/dealiased Fourier state for all tail budgets.
    tail_weights=sels.reshape(len(fixed),-1).astype(float)
    tail_weights_z=tail_weights*k2.ravel()[None,:]
    tail_weights_q=tail_weights_z*k2.ravel()[None,:]
    cum=np.zeros((4,len(fixed)))
    def rates(v,rhs_v):
        w=np.sum(abs(v)**2,axis=0).ravel()*norm
        tr=norm*np.real(np.sum(np.conj(v)*(rhs_v+nu*k2*v),axis=0)).ravel()
        return np.array([tail_weights@tr, nu*(tail_weights_z@w),tail_weights_z@tr,nu*(tail_weights_q@w)])
    def strain_four(v):
        return np.array([.5j*(K[j]*v[i]+K[i]*v[j]) for i,j in pairs])
    def det_int(s):
        a,b,c,d,e,f=inv(s)
        return float(vol*np.mean(a*b*c+2*d*e*f-a*f*f-b*e*e-c*d*d))
    def diag(t,v):
        w=abs(v)**2
        e=float(.5*norm*np.sum(w)); z=float(.5*norm*np.sum(w*k2))
        Q=float(.5*norm*np.sum(w*k2*k2))
        nl=nonlin(v)
        tr=norm*np.real(np.sum(np.conj(v)*nl,axis=0))
        P=float(np.sum(tr*k2))
        S=strain_four(v)
        Pdet=-4*det_int(S)
        require(abs(P-Pdet)<=1e-8*max(1,abs(P),abs(Pdet)),"Betchov replay")
        require(abs(float(tr.sum()))<=1e-9*max(1,np.sum(abs(tr))),"nonlinear energy")
        zs=nu**4/E0; ell=1+math.log1p(z/zs)
        base=max(((nu/E0)**2*(z+zs)*ell**2)**(1/3),
                 ((nu/E0)**2*(z+zs)**2*ell**2/e)**(1/5))
        base=2.**math.floor(math.log2(base))
        vals=[]
        for kk in fixed:
            sel=k2>kk**2
            H=float(.5*norm*np.sum(w*k2*sel))
            Qh=float(.5*norm*np.sum(w*k2*k2*sel))
            hi=float(-4*det_int(S*sel))
            mix=P-hi
            flux=float(np.sum(tr*sel))
            diss=2*nu*H
            val=dict(k=kk,H=H,Qh=Qh,E_tail=float(.5*norm*np.sum(w*sel)),H_over_Z=H/z,gate_proxy_ratio=H/(400*nu**2*kk),
                     signed_high=hi-2*nu*Qh,signed_mixed=mix-2*nu*(Q-Qh),
                     energy_tail_flux=flux,energy_tail_diss=diss,enstrophy_tail_flux=float(np.sum(tr*k2*sel)),enstrophy_tail_diss=2*nu*Qh)
            require(abs((val["signed_high"]+val["signed_mixed"])-(P-2*nu*Q))<1e-8*max(1,abs(P),2*nu*Q),"signed split")
            vals.append(val)
        above=[r for r in vals if r["k"]>=base]
        absorbing=[r for r in above if r["gate_proxy_ratio"]<=1]
        chosen=absorbing[0] if absorbing else None
        row=dict(t=t,E=e,Z=z,P=P,D=2*nu*Q,clock=(E0-e)/E0,base_proxy=base,
                 resolved_absorption_proxy_k=chosen["k"] if chosen else None,
                 expansion_proxy=math.log2(chosen["k"]/base) if chosen else None,
                 k_rows=vals,integrated_tail_budgets=cum.tolist())
        return row
    rows=[diag(0.,v)]; t=0.; steps=0; nxt=T/samples; energy_res=0.; total_diss=0.
    while t<T-1e-14:
        umax=float(np.max(np.sqrt(np.sum(inv(v)**2,axis=0))))
        dt=min(dtmax,.16*dx/max(umax,1e-12),.20/(nu*np.max(k2[mask])),T-t,max(nxt-t,1e-14))
        a=rhs(v); vb=v+dt*a/2; b=rhs(vb); vc=v+dt*b/2; c=rhs(vc); vd=v+dt*c; d=rhs(vd)
        cum+=dt*(rates(v,a)+2*rates(vb,b)+2*rates(vc,c)+rates(vd,d))/6
        def diss(w): return nu*norm*np.sum(abs(w)**2*k2)
        total_diss+=float(dt*(diss(v)+2*diss(vb)+2*diss(vc)+diss(vd))/6)
        v=proj(v+dt*(a+2*b+2*c+d)/6)
        t+=dt; steps+=1
        require(np.isfinite(v).all() and steps<20000,"numerical integration failed")
        if t>=nxt-1e-12 or t>=T-1e-12:
            rows.append(diag(t,v)); nxt+=T/samples
            energy_res=max(energy_res,abs(rows[-1]["E"]-E0+total_diss)/E0)
    crossings={}
    for i,kk in enumerate(fixed):
        ratios=[r["k_rows"][i]["gate_proxy_ratio"] for r in rows]
        crossings[str(kk)]=dict(initial=ratios[0],final=ratios[-1],
            max=max(ratios),entries=sum(a>1 and b<=1 for a,b in zip(ratios,ratios[1:])),
            exits=sum(a<=1 and b>1 for a,b in zip(ratios,ratios[1:])),
            positive_net_flux_samples=sum(r["k_rows"][i]["energy_tail_flux"]>r["k_rows"][i]["energy_tail_diss"] for r in rows))
    life=lifecycles(rows,fixed,nu,E0)
    balance=max(life[k]["energy_balance_error"] for k in life)
    hbalance=max(life[k]["enstrophy_balance_error"] for k in life)
    summary=dict(scope="T3_NUMERICAL_PROXY_ONLY",n=n,L=L,nu=nu,E0=E0,profile=profile,T=T,dtmax=dtmax,
        steps=steps,samples=len(rows),max_energy_balance_error=energy_res,
        energy_nonincreasing=all(b["E"]<=a["E"]+1e-9*E0 for a,b in zip(rows,rows[1:])),
        resolved_proxy_samples=sum(r["resolved_absorption_proxy_k"] is not None for r in rows),
        crossings=crossings,lifecycle=life,max_tail_energy_balance_error=balance,max_tail_enstrophy_balance_error=hbalance,initial_Z=rows[0]["Z"],peak_Z=max(r["Z"] for r in rows),final_Z=rows[-1]["Z"],
        quality="PASS" if max(energy_res,balance,hbalance)<1e-5 else "UNKNOWN",R3_gate="UNKNOWN",universal_regularity="UNKNOWN")
    Path(output).parent.mkdir(parents=True,exist_ok=True)
    Path(output).write_text(json.dumps(dict(summary=summary,rows=rows),indent=2))
    print("HY_TAIL05_NUMERIC",json.dumps(summary),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mode",choices=("exact","numeric"),required=True)
    p.add_argument("--n",type=int,default=32); p.add_argument("--L",type=float,default=6.283185307179586)
    p.add_argument("--nu",type=float,default=.015); p.add_argument("--E0",type=float,default=31.006276680299816)
    p.add_argument("--T",type=float,default=24); p.add_argument("--dt",type=float,default=.04)
    p.add_argument("--samples",type=int,default=96)
    p.add_argument("--profile",choices=("gaussian","taylor-green"),default="taylor-green")
    p.add_argument("--out",default="runs/hy-tail05/numeric.json")
    a=p.parse_args()
    require(a.samples>=24,"samples")
    if a.mode=="exact": exact()
    else: numeric(a.n,a.L,a.nu,a.E0,a.T,a.dt,a.profile,a.out,a.samples)
