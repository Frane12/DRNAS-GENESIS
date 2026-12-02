#!/usr/bin/env python3
"""Periodic Galerkin diagnostics of the ORCH28 energy-measure target.
No continuum-in-time or whole-space certificate."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
import ns_sat_realizability03 as ex

def require(x,msg):
    if not x: raise ValueError(msg)

def simulate(name,N,H,T):
    u=next(v for k,v,_,_ in ex.witness_fields() if k==name)
    require(not ex.divergence(u),"source divergence")
    j=np.rint(np.fft.fftfreq(N)*N).astype(int)
    K=np.array(np.meshgrid(j,j,j,indexing="ij"))
    k2=np.sum(K*K,axis=0);mask=np.max(abs(K),axis=0)<N/3
    inv=np.divide(1.,k2,out=np.zeros_like(k2,dtype=float),where=k2>0)
    h=np.zeros((3,N,N,N),complex)
    for i,p in enumerate(u):
        for k,(a,b) in p.items(): h[(i,)+tuple(x%N for x in k)]=complex(float(a),float(b))
    def proj(f):
        f=(f-K*np.sum(K*f,axis=0)*inv)*mask
        f[:,0,0,0]=0
        return f
    def back(f):return np.fft.ifftn(f,axes=(1,2,3),norm="forward").real
    def fft(f):return np.fft.fftn(f,axes=(1,2,3),norm="forward")
    def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def nonlin(f):return proj(fft(cross(back(f),back(1j*cross(K,f)))))
    def rhs(f):return nonlin(f)-k2*f
    h=proj(h)
    E0=float(ex.inner(u,u)/2);Z0=float(ex.inner(ex.curl(u),ex.curl(u))/2)
    def measure(t,f):
        n=nonlin(f)
        power=np.sum(abs(f)**2,axis=0)
        E=float(power.sum()/2);Z=float((k2*power).sum()/2)
        P=float(np.sum(k2*np.sum((f.conj()*n).real,axis=0)))
        D=float(np.sum(k2*k2*power))
        # Triangle inequality for finite Fourier polynomial, with floating
        # coefficient evaluation only. Not a certified numerical enclosure.
        M=float(np.sum(np.sqrt(k2*power)))
        Kcap=M/(1+Z)
        Kneed=max(0.,P-D)/(2*Z*(1+Z)) if Z>0 else 0.
        div=float(np.max(abs(np.sum(K*f,axis=0))))
        tail=float(np.sum((k2*power)[np.max(abs(K),axis=0)>=.8*(N/3)])/max(2*Z,1e-300))
        defect=float(abs(np.sum((f.conj()*n).real)))
        require(np.isfinite([E,Z,P,D,M,Kcap,Kneed,div,tail,defect]).all() and E>0 and Z>0,"invalid sample")
        require(div<1e-8 and defect<1e-8*max(1,E,abs(P)),"projection or energy cancellation")
        require(P<=2*M*Z+1e-8*max(1,abs(P),M*Z),"strain cap consistency")
        return [t,E,Z,P,D,Kcap,Kneed,tail,div,defect]
    rows=[measure(0.,h)]
    require(abs(rows[0][1]-E0)<1e-9*max(1,E0) and abs(rows[0][2]-Z0)<1e-9*max(1,Z0),"exact source normalization")
    t=0.;steps=0
    for target in np.linspace(0,T,33)[1:]:
        while target-t>1e-13:
            speed=float(np.max(np.sqrt(np.sum(back(h)**2,axis=0))))
            dt=min(1/H,target-t,.25*(2*np.pi/N)/max(speed,1e-12),.3/max(1,float(k2[mask].max())))
            require(dt>1e-12 and steps<16000,"resource/CFL limit")
            a=rhs(h);b=rhs(proj(h+dt*a/2));c=rhs(proj(h+dt*b/2));d=rhs(proj(h+dt*c))
            h=proj(h+dt*(a+2*b+2*c+d)/6);t+=dt;steps+=1
        t=float(target);rows.append(measure(t,h))
    r=np.asarray(rows)
    de=-np.diff(r[:,1])
    require(np.min(de)>=-1e-10*E0,"sampled energy increase")
    de=np.maximum(de,0.)
    # Sampled trapezoid on the energy measure, not an interval bound.
    cap=(r[:-1,5]+r[1:,5])/2
    need=(r[:-1,6]+r[1:,6])/2
    bins={}
    for k,e in zip(cap,de):
        j=math.floor(math.log2(max(float(k),1e-300)))
        bins[str(j)]=bins.get(str(j),0.)+float(e)
    trap=getattr(np,"trapezoid",None) or np.trapz
    energy_error=abs(r[-1,1]-E0+2*trap(r[:,2],r[:,0]))/E0
    z_error=abs(r[-1,2]-Z0-trap(r[:,3]-r[:,4],r[:,0]))/Z0
    result=dict(N=N,H=H,T=T,steps=steps,E0=E0,Z0=Z0,Efinal=float(r[-1,1]),Zfinal=float(r[-1,2]),
        peak_Z=float(r[:,2].max()),clock_cap_sampled=float(np.dot(cap,de)),clock_required_sampled=float(np.dot(need,de)),
        energy_bin_mass=bins,max_Kcap=float(r[:,5].max()),max_tail=float(r[:,7].max()),
        energy_balance_error=float(energy_error),enstrophy_balance_error=float(z_error),
        log_Z_growth=float(np.log((1+r[-1,2])/(1+Z0))))
    return r,result

def main():
    a=argparse.ArgumentParser();a.add_argument("--out",type=Path,required=True)
    a.add_argument("--case",choices=("shear","two_shell","max_stretch"),required=True);a=a.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    reports=[];data=[]
    for N,H in ((16,128),(16,256),(24,256),(32,256)):
        r,s=simulate(a.case,N,H,.25);reports.append(s);data.append(r)
        np.savetxt(a.out/f"N{N}_H{H}.csv",r,delimiter=",",comments="",header="t,E,Z,P,D,Kcap,Kneed,tail,div,energy_defect")
        print("NS_ENERGY29_SAMPLE",json.dumps(s),flush=True)
    comparisons=[]
    for x,y in zip(reports,reports[1:]):
        comparisons.append({k:abs(x[k]-y[k])/max(1e-9,abs(y[k])) for k in ("Efinal","Zfinal","peak_Z","clock_cap_sampled")})
    qualified=all(s["energy_balance_error"]<=.02 and s["enstrophy_balance_error"]<=.05 and s["max_tail"]<=.05 for s in reports) and all(max(c.values())<=.05 for c in comparisons)
    result=dict(case=a.case,scope="T3_FINITE_GALERKIN_SAMPLED_ENERGY_MEASURE",reports=reports,comparisons=comparisons,
        verdict="REFINED_NUMERICAL_DIAGNOSTIC" if qualified else "UNKNOWN_REFINEMENT",
        universal_regularity="UNKNOWN",trajectory_integral_bound="UNKNOWN",registered_nhc_certificate=False)
    (a.out/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print("NS_ENERGY29_SUMMARY",json.dumps(result),flush=True)
if __name__=="__main__":main()
