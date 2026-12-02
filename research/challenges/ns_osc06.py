#!/usr/bin/env python3
"""Forced nonlinear vortex response, phase search and post-pulse integral audit.
Periodic normalized torus; finite dealiased numerical experiments only.
The force has two orthogonal unit-RMS spatial patterns and equal
time-integrated squared norm for every tested positive frequency and phase.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
from scipy.fft import fftn,ifftn

def run(N,H,nu,amp,f,phase,nonlinear=True,Ton=2.,T=3.5,single=False,keep=False):
    x=np.arange(N)*2*np.pi/N; X,Y,Z=np.meshgrid(x,x,x,indexing="ij")
    k=np.rint(np.fft.fftfreq(N)*N).astype(int); K=np.array(np.meshgrid(k,k,k,indexing="ij"))
    A=np.sum(K*K,axis=0); mask=np.max(abs(K),axis=0)<=((N-1)//3)
    inv=np.divide(1.,A,out=np.zeros_like(A,dtype=float),where=A!=0); axes=(1,2,3)
    def proj(h):return (h-K*np.sum(K*h,axis=0)*inv)*mask
    def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def inner(a,b):return float(np.sum((a.conj()*b).real))
    F1=proj(fftn(np.array([np.sin(Y),np.zeros_like(X),np.sin(X)]),axes=axes,norm="forward"))
    F2=proj(fftn(np.array([np.sin(Z),np.zeros_like(X),-np.sin(X+Y)]),axes=axes,norm="forward"))
    assert abs(inner(F1,F1)-1)<1e-12 and abs(inner(F2,F2)-1)<1e-12 and abs(inner(F1,F2))<1e-12
    if single:
        F1=proj(fftn(np.array([np.sqrt(2)*np.sin(Y),np.zeros_like(X),np.zeros_like(X)]),axes=axes,norm="forward"))
        F2=np.zeros_like(F1)
    w=2*np.pi*f; p=np.deg2rad(phase)
    h=np.zeros_like(F1)
    def force(t,on):
        return amp*(np.cos(w*t)*F1+np.cos(w*t+p)*F2) if on else np.zeros_like(F1)
    def evaluate(t,h,on):
        F=force(t,on)
        if nonlinear:
            u=ifftn(h,axes=axes,norm="forward").real
            omega=ifftn(1j*cross(K,h),axes=axes,norm="forward").real
            B=proj(fftn(cross(u,omega),axes=axes,norm="forward"))
        else:B=np.zeros_like(h)
        E=inner(h,h)/2; Z=inner(h,A*h)/2
        P=inner(A*h,B); D=nu*inner(A*h,A*h); W=inner(h,F); V=inner(A*h,F)
        r=B-nu*A*h+F
        norm=2*E
        m=Z/E if E>1e-24 else 0.
        mdot=0.; ml=0.; mf=0.; md=0.
        if E>1e-24:
            v=h/np.sqrt(norm); av=(A-m)*v
            ml=2*inner(av,B/np.sqrt(norm)); mf=2*inner(av,F/np.sqrt(norm)); md=2*nu*inner(av,av)
            mdot=ml+mf-md
            independent=inner(A*h,r)/E-Z*inner(h,r)/(E*E)
            assert abs(mdot-independent)<1e-7*max(1.,abs(mdot),abs(independent))
        data=np.array([W,max(W,0),max(-W,0),2*nu*Z,P,D,V,inner(F,F),ml,mf,md,mdot,inner(h,B)])
        return r,data,E,Z,m
    dt=1/H; steps=round(T*H); switch=round(Ton*H)
    assert abs(switch*dt-Ton)<1e-12 and abs(steps*dt-T)<1e-12
    budget=np.zeros(13); off=None; maxZ=0.; max_post=0.; Eoff=Zoff=moff=0.; max_energy_error=0.; max_Z_error=0.; max_skew=0.
    post_pos=post_neg=post_signed=0.; prev_post=None; crossings=0; last_sign=0; trace=[]
    for i in range(steps):
        t=i*dt; on=i<switch
        a,ba,_,_,_=evaluate(t,h,on)
        b,bb,_,_,_=evaluate(t+dt/2,h+dt*a/2,on)
        c,bc,_,_,_=evaluate(t+dt/2,h+dt*b/2,on)
        d,bd,_,_,_=evaluate(t+dt,h+dt*c,on)
        h=proj(h+dt*(a+2*b+2*c+d)/6)
        budget+=dt*(ba+2*bb+2*bc+bd)/6
        max_skew=max(max_skew,*(abs(v[12]) for v in (ba,bb,bc,bd)))
        tt=(i+1)*dt
        _,v,E,Z,m=evaluate(tt,h,i+1<switch)
        maxZ=max(maxZ,Z)
        max_energy_error=max(max_energy_error,abs(E-budget[0]+budget[3]))
        max_Z_error=max(max_Z_error,abs(Z-budget[4]+budget[5]-budget[6]))
        if i+1==switch:
            off=budget.copy(); Eoff,Zoff,moff=E,Z,m
        if i+1>=switch:
            max_post=max(max_post,Z)
            if prev_post is not None:
                # RK quadrature for signed m and positive/negative portions
                post_signed+=dt*(ba[11]+2*bb[11]+2*bc[11]+bd[11])/6
                post_pos+=dt*(max(ba[11],0)+2*max(bb[11],0)+2*max(bc[11],0)+max(bd[11],0))/6
                post_neg+=dt*(max(-ba[11],0)+2*max(-bb[11],0)+2*max(-bc[11],0)+max(-bd[11],0))/6
                sign=1 if v[11]>1e-8 else (-1 if v[11]<-1e-8 else 0)
                if sign and last_sign and sign!=last_sign:crossings+=1
                if sign:last_sign=sign
            prev_post=tt
        if keep and ((i+1)%max(1,H//100)==0 or i+1==switch or i+1==steps):
            trace.append([tt,E,Z,m,v[0],v[4],v[5],v[6],v[8],v[9],v[10],v[11]])
    assert off is not None
    target=amp*amp*Ton*(.5 if single else 1.)
    assert abs(off[7]-target)<1e-8*max(1.,target)
    assert max_skew<1e-8*max(1.,maxZ)
    assert abs(budget[0]-off[0])<1e-10
    result=dict(N=N,H=H,nu=nu,amplitude=amp,frequency=f,phase=phase,nonlinear=nonlinear,
        force_squared_integral=float(off[7]),work_net=float(off[0]),work_positive=float(off[1]),work_returned=float(off[2]),
        E_off=Eoff,Z_off=Zoff,m_off=moff,E_end=E,Z_end=Z,m_end=m,
        Z_max=maxZ,Z_post_max=max_post,post_peak_ratio=max_post/max(Zoff,1e-24),
        post_m_gain=post_pos,post_m_loss=post_neg,post_m_net=post_signed,post_m_crossings=crossings,
        post_m_balance_error=abs(m-moff-post_signed),
        energy_error=max_energy_error,enstrophy_error=max_Z_error,skew_error=max_skew,
        energy_relative_error=max_energy_error/max(1.,off[1]),
        enstrophy_relative_error=max_Z_error/max(1.,maxZ),
        scope="Finite periodic spectral simulation, not continuum regularity.")
    if single:
        # Exact response to A*cos(w*t) in a single eigenmode, then heat decay.
        s=amp*(nu*np.cos(w*Ton)+w*np.sin(w*Ton)-nu*np.exp(-nu*Ton))/(nu*nu+w*w)
        expected=.5*s*s
        assert abs(Eoff-expected)<1e-6*max(1.,expected)
        assert abs(E-expected*np.exp(-2*nu*(T-Ton)))<1e-6*max(1.,expected)
    return result,np.array(trace)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--frequency",type=float,required=True,choices=(.5,1.,2.,4.))
    p.add_argument("--amplitude",type=float,default=16.)
    p.add_argument("--nu",type=float,default=1.)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    control,_=run(12,256,a.nu,a.amplitude,a.frequency,0,True,single=True)
    rows=[]
    def record(n,h,phase,nl,keep=False):
        r,tr=run(n,h,a.nu,a.amplitude,a.frequency,phase,nl,keep=keep)
        rows.append(r);print("NS_OSC06_ROW "+json.dumps(r),flush=True)
        if keep:
            np.savetxt(a.out/f"trajectory_{n}_{h}_{phase}_{int(nl)}.csv",tr,delimiter=",",comments="",
                header="t,E,Z,m,force_work,stretching,viscous_Z,force_Z,m_nonlinear,m_force,m_dissipation,m_rate")
        (a.out/"rows.json").write_text(json.dumps(rows,indent=2))
        return r
    coarse=[record(16,256,phase,nl) for phase in range(0,360,45) for nl in (False,True)]
    ns=[r for r in coarse if r["nonlinear"]]
    linear={r["phase"]:r for r in coarse if not r["nonlinear"]}
    for r in ns:r["nonlinear_Z_ratio"]=r["Z_max"]/max(linear[r["phase"]]["Z_max"],1e-24)
    objectives={"Z_max_high":max(ns,key=lambda r:r["Z_max"]),"Z_max_low":min(ns,key=lambda r:r["Z_max"]),
                "net_work_high":max(ns,key=lambda r:r["work_net"]),
                "post_peak_high":max(ns,key=lambda r:r["post_peak_ratio"])}
    phases=sorted({r["phase"] for r in objectives.values()})
    # Adaptive phase refinement: neighbors around extrema not used in initial search.
    extra=sorted({(p+d)%360 for p in phases for d in (-22.5,22.5)})
    held=[record(16,256,p,True) for p in extra]
    candidates=ns+held
    final=[max(candidates,key=lambda r:r["Z_max"]),min(candidates,key=lambda r:r["Z_max"]),
           max(candidates,key=lambda r:r["work_net"]),max(candidates,key=lambda r:r["post_peak_ratio"])]
    chosen=sorted({r["phase"] for r in final})
    comparisons=[]
    for phase in chosen:
        old=next(r for r in candidates if r["phase"]==phase)
        time=record(16,512,phase,True)
        fine=record(24,512,phase,True,True)
        # Compare temporal and spatial refinement separately, keep raw diagnostics.
        cols=("Z_max","work_net","Z_end","post_peak_ratio")
        diff=lambda x,y:{k:abs(x[k]-y[k])/max(abs(y[k]),1e-12) for k in cols}
        comparisons.append(dict(phase=phase,temporal=diff(old,time),spatial=diff(time,fine),
            fine=fine))
    # No universal inference from observed maxima. Distinguish CI success and convergence.
    report=dict(control=control,frequency=a.frequency,nu=a.nu,amplitude=a.amplitude,
        initial_phase_grid=list(range(0,360,45)),adaptive_phases=extra,selected_phases=chosen,
        objectives={k:r["phase"] for k,r in objectives.items()},comparisons=comparisons,
        numerical_agreement=all(v<=.02 for r in comparisons for d in ("temporal","spatial") for v in r[d].values()),
        budget_checks=all(r["energy_relative_error"]<1e-4 and r["enstrophy_relative_error"]<1e-4 for r in rows),
        missing_lemma="Uniform post-force continuum continuation bound, not a phase-grid observation.",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    (a.out/"summary.json").write_text(json.dumps(report,indent=2))
    print("NS_OSC06_SUMMARY "+json.dumps(report),flush=True)

if __name__=="__main__":main()
