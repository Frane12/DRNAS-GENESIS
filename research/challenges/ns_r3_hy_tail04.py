#!/usr/bin/env python3
"""HY-TAIL04: conditional R3 occupation criterion; separate periodic dynamics."""
from fractions import Fraction as F
from functools import lru_cache
import argparse, json, math, hashlib
from pathlib import Path
from ns_osgood_spectral_tail02 import cutoff
from ns_r3_hy_tail03 import gaussian_tail_fraction, high_raw, kap, clock_rate

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def expansion(m):
    require(isinstance(m,int) and m>=0,"expansion")
    return F(2)**((5*m+1)//2)

def expanded_rate(nu,e0,e,z,h,m):
    nu,e0,e,z,h=map(F,(nu,e0,e,z,h))
    require(h>=0,"tail norm")
    base,_,_,zs,L=cutoff(nu,e0,e,z)
    k=base*2**m
    frac=min(F(1),h/z) if z else F(1)
    low=expansion(m)*(1+2*frac)/27
    high=e0*h*h/(kap(nu)*(z+zs)*L)
    raw=high_raw(nu,k,h)
    if z:
        high=min(high,e0*raw/(z*(z+zs)*L))
    elif not raw:
        high=F(0)
    return k,low,high

@lru_cache(maxsize=None)
def tail(r):
    return gaussian_tail_fraction(r)

def exact():
    fixtures=0; rows=[]
    for nu in map(F,(1,2,4)):
        for e0 in map(F,(1,16,256)):
            for z in map(F,(1,16,256)):
                for h in (F(0),z/4,z):
                    a=expanded_rate(nu,e0,e0,z,h,0)
                    assert a==clock_rate(nu,e0,e0,z,h)[:3]
                    for m in range(9):
                        k,low,high=expanded_rate(nu,e0,e0,z,h,m)
                        assert low>=0 and high>=0
                        if h<=400*nu**2*k: assert high==0
                        assert expansion(m)**2>=2**(5*m)
                        fixtures+=1
    for e0 in map(F,(1,16,256,4096)):
        for q in map(F,(1,2,4,8,16,32,64)):
            z=F(247,31)*e0*q**4
            base,*_=cutoff(1,e0,e0,z)
            candidates=[]
            for m in range(17):
                k=base*2**m
                r=k/q**2
                h0,h1=tail(r)
                # Independent full-space moment bound H/Z <= (Q/Z)/k^2.
                # Gaussian radial moments: Q/Z=(2525/247) q^4.
                h1=min(h1,F(2525,247)/r**2)
                assert h0<=h1
                kk,lo,hi=expanded_rate(1,e0,e0,z,z*h1,m)
                assert kk==k
                candidates.append((lo+hi,m,z*h1<=400*k,lo,hi))
            absorbing=[r for r in candidates if r[2]]
            require(bool(absorbing),"no tested initial absorption")
            first=absorbing[0]
            best=min(candidates)
            assert best[0]<=candidates[0][0]
            row=dict(E0=str(e0),q=str(q),base=str(base),first_absorption_m=first[1],
                     best_m=best[1],base_bound=float(candidates[0][0]),
                     selected_bound=float(best[0]),absorption_bound=float(first[0]))
            rows.append(row)
            print("HY_TAIL04_INITIAL",json.dumps(row),flush=True)
    # Exact occupation models: m may be unbounded, but weighted clock can converge.
    good=sum((F(1,2**(n+1))*expansion(n//4) for n in range(64)),F(0))
    bad=sum((F(1,2**(n+1))*expansion(n) for n in range(64)),F(0))
    assert good<4 and bad>2**60
    print("HY_TAIL04_EXACT",json.dumps(dict(status="PASS",fixtures=fixtures,
          initial_R3_spectra=len(rows),base_absorption=sum(r["first_absorption_m"]==0 for r in rows),
          improved_initial_bound=sum(r["selected_bound"]<r["base_bound"] for r in rows),
          max_expansion=max(r["first_absorption_m"] for r in rows),
          good_occupation_partial=str(good),bad_occupation_partial=str(bad),
          source="HY-TAIL03 Gaussian initial family",continuous_R3_source="NOT_RUN",
          universal_regularity="UNKNOWN")),flush=True)

def numeric(n,L,nu,E0,T,dtmax,profile,output):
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
            val=dict(k=kk,H=H,Qh=Qh,H_over_Z=H/z,gate_proxy_ratio=H/(400*nu**2*kk),
                     signed_high=hi-2*nu*Qh,signed_mixed=mix-2*nu*(Q-Qh),
                     energy_tail_flux=flux,energy_tail_diss=diss)
            require(abs((val["signed_high"]+val["signed_mixed"])-(P-2*nu*Q))<1e-8*max(1,abs(P),2*nu*Q),"signed split")
            vals.append(val)
        above=[r for r in vals if r["k"]>=base]
        absorbing=[r for r in above if r["gate_proxy_ratio"]<=1]
        chosen=absorbing[0] if absorbing else None
        row=dict(t=t,E=e,Z=z,P=P,D=2*nu*Q,clock=(E0-e)/E0,base_proxy=base,
                 resolved_absorption_proxy_k=chosen["k"] if chosen else None,
                 expansion_proxy=math.log2(chosen["k"]/base) if chosen else None,
                 k_rows=vals)
        return row
    rows=[diag(0.,v)]; t=0.; steps=0; nxt=T/24; energy_res=0.; total_diss=0.
    while t<T-1e-14:
        umax=float(np.max(np.sqrt(np.sum(inv(v)**2,axis=0))))
        dt=min(dtmax,.16*dx/max(umax,1e-12),.20/(nu*np.max(k2[mask])),T-t,max(nxt-t,1e-14))
        a=rhs(v); vb=v+dt*a/2; b=rhs(vb); vc=v+dt*b/2; c=rhs(vc); vd=v+dt*c; d=rhs(vd)
        def diss(w): return nu*norm*np.sum(abs(w)**2*k2)
        total_diss+=float(dt*(diss(v)+2*diss(vb)+2*diss(vc)+diss(vd))/6)
        v=proj(v+dt*(a+2*b+2*c+d)/6)
        t+=dt; steps+=1
        require(np.isfinite(v).all() and steps<20000,"numerical integration failed")
        if t>=nxt-1e-12 or t>=T-1e-12:
            rows.append(diag(t,v)); nxt+=T/24
            energy_res=max(energy_res,abs(rows[-1]["E"]-E0+total_diss)/E0)
    crossings={}
    for i,kk in enumerate(fixed):
        ratios=[r["k_rows"][i]["gate_proxy_ratio"] for r in rows]
        crossings[str(kk)]=dict(initial=ratios[0],final=ratios[-1],
            max=max(ratios),entries=sum(a>1 and b<=1 for a,b in zip(ratios,ratios[1:])),
            exits=sum(a<=1 and b>1 for a,b in zip(ratios,ratios[1:])),
            positive_net_flux_samples=sum(r["k_rows"][i]["energy_tail_flux"]>r["k_rows"][i]["energy_tail_diss"] for r in rows))
    summary=dict(scope="T3_NUMERICAL_PROXY_ONLY",n=n,L=L,nu=nu,E0=E0,profile=profile,T=T,dtmax=dtmax,
        steps=steps,samples=len(rows),max_energy_balance_error=energy_res,
        energy_nonincreasing=all(b["E"]<=a["E"]+1e-9*E0 for a,b in zip(rows,rows[1:])),
        resolved_proxy_samples=sum(r["resolved_absorption_proxy_k"] is not None for r in rows),
        crossings=crossings,initial_Z=rows[0]["Z"],peak_Z=max(r["Z"] for r in rows),final_Z=rows[-1]["Z"],
        quality="PASS" if energy_res<1e-5 else "UNKNOWN",R3_gate="UNKNOWN",universal_regularity="UNKNOWN")
    Path(output).parent.mkdir(parents=True,exist_ok=True)
    Path(output).write_text(json.dumps(dict(summary=summary,rows=rows),indent=2))
    print("HY_TAIL04_NUMERIC",json.dumps(summary),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mode",choices=("exact","numeric"),required=True)
    p.add_argument("--n",type=int,default=32); p.add_argument("--L",type=float,default=8)
    p.add_argument("--nu",type=float,default=1); p.add_argument("--E0",type=float,default=16)
    p.add_argument("--T",type=float,default=.4); p.add_argument("--dt",type=float,default=.01)
    p.add_argument("--profile",choices=("gaussian","taylor-green"),default="gaussian")
    p.add_argument("--out",default="runs/hy-tail04/numeric.json")
    a=p.parse_args()
    if a.mode=="exact": exact()
    else: numeric(a.n,a.L,a.nu,a.E0,a.T,a.dt,a.profile,a.out)
