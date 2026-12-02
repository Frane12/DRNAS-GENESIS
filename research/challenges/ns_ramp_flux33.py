#!/usr/bin/env python3
"""FLUX33: higher-resolution finite periodic diagnostics, not a PDE certificate.
Numerical kernel adapted from immutable RAMP32 head, unchanged equation and datum."""
import argparse,json
from pathlib import Path
SOURCE="974a7d650e8b33d33642b65dceada79b5bad40a5"
def require(ok,msg):
    if not ok: raise ValueError(msg)
def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+"\n")
def numeric(out,n,refine,T):
    import numpy as np
    # volume-normalized T3, exactly the CLOSURE29 concentrated initial datum.
    require(n in (64,96,128) and refine in (1,2) and T>0 and T*32==int(T*32),"bad profile")
    nu=.01; k1=np.fft.fftfreq(n,1/n)
    k=np.stack(np.meshgrid(k1,k1,k1,indexing="ij"))
    k2=np.sum(k*k,axis=0); safe=np.where(k2==0,1,k2)
    mask=np.all(np.abs(k)<n/3,axis=0)&(k2>0)
    maxk2=float(np.max(k2[mask]))
    near=np.max(np.abs(k),axis=0)>=.75*n/3
    ax=(-3,-2,-1)
    def fft(a):return np.fft.fftn(a,axes=ax)/n**3
    def ifft(a):return np.fft.ifftn(a*n**3,axes=ax).real
    def proj(a):return (a-k*np.sum(k*a,axis=0)/safe)*mask
    def cross(a,b):return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
    x,y,z=np.meshgrid(*(3*[2*np.pi*np.arange(n)/n]),indexing="ij")
    tg=np.stack((np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)))
    abc=np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)))
    hi=np.stack((np.sin(3*z),np.sin(3*x),np.sin(3*y)))
    u=proj(fft(2.5*tg+.7*abc+.5*hi))
    def energies(a):
        v=np.sum(np.abs(a)**2,axis=0)
        return float(.5*np.sum(v)),float(.5*np.sum(k2*v)),v
    E0,Z0,_=energies(u)
    require(abs(E0-1.70375)<1e-12 and abs(Z0-4.76625)<1e-12,"initial source drift")
    peak=Z0
    # kappa=1, Z_*=1; numerical record gate uses sampled step endpoints.
    R=.5
    while (4*R)**3<=1+peak:R*=2
    def weights(R):return np.maximum(k2-R*R,0)
    def H(a,R):
        return float(.5*np.sum(weights(R)*np.sum(np.abs(a)**2,axis=0)))
    def storage(a,R):return H(a,R)**2/(2*R*R)
    def terms(a,R):
        v=ifft(a);w=ifft(1j*cross(k,a))
        nl=proj(fft(cross(v,w)))
        transfer=np.sum((np.conj(a)*nl).real,axis=0)
        e,z,amp=energies(a);weight=weights(R)
        h=float(.5*np.sum(weight*amp));g=float(.5*np.sum(weight*k2*amp))
        N=float(np.sum(weight*transfer))
        d=float(nu*np.sum(k2*k2*amp))
        P=float(np.sum(k2*transfer))
        rhs=nl-nu*k2*a
        # F'=flux - dissipation, E'=-2nu Z, Z'=P-d.
        rates=np.array([h*N/(R*R),2*nu*h*g/(R*R),h*h,2*nu*z,P-d],dtype=float)
        vel=float(np.sqrt(np.max(np.sum(v*v,axis=0))))
        diag=dict(E=e,Z=z,P=P,D=d,net=P-d,H=h,N=N,tail=float(.5*np.sum(k2[near]*amp[near])/max(z,1e-300)),
            div=float(np.max(np.abs(np.sum(k*a,axis=0)))),
            nonlinear_energy=abs(float(np.sum(transfer)))/max(1,e),
            reserve=g-R*R*h)
        return rhs,rates,vel,diag,w
    t=0.;steps=0;total=np.zeros(5);jumps=0.;max_flux=0.;positive_jumps=0;switches=[]
    f0=storage(u,R)
    max_energy_error=max_storage_error=max_z_error=0.
    sample=[]; peak_t=0.;peak_tail=0.;first_cross=None;prev=None
    def observe():
        nonlocal peak_tail,first_cross,prev
        _,_,_,d,w=terms(u,R)
        grad=np.stack([ifft(1j*k[j]*u) for j in range(3)],axis=1)
        p=float(np.mean(np.einsum("ixyz,ijxyz,jxyz->xyz",w,grad,w)))
        d["vortex_error"]=abs(p-d["P"])/max(1,abs(p),abs(d["P"]))
        require(d["vortex_error"]<1e-7 and d["div"]<1e-7 and d["nonlinear_energy"]<1e-7,"identity failure")
        require(d["reserve"]>=-1e-7,"spectral reserve failure")
        peak_tail=max(peak_tail,d["tail"])
        if prev is not None and first_cross is None and prev["t"]>=.5 and prev["net"]>0 and d["net"]<=0:
            first_cross=[prev["t"],t]
        v=dict(t=t,R=R,record_peak=peak,flux=float(total[0]),H2_integral=float(total[2]),
               signed_jumps=jumps,**d)
        sample.append(v);prev=v
    observe()
    for m in range(1,int(T*32)+1):
        target=m/32
        while t<target-1e-13:
            a,ia,vel,diag,_=terms(u,R)
            dt=min(1/(128*refine),.6/(refine*max(1e-12,vel)*maxk2**.5),.8/(nu*maxk2),target-t)
            require(dt>1e-12 and steps<24000,"time-step budget exhausted")
            b,ib,*_=terms(u+dt*a/2,R)
            c,ic,*_=terms(u+dt*b/2,R)
            d,id_,*_=terms(u+dt*c,R)
            u=proj(u+dt*(a+2*b+2*c+d)/6)
            total+=dt*(ia+2*ib+2*ic+id_)/6
            t+=dt;steps+=1
            require(bool(np.all(np.isfinite(u))) and bool(np.all(np.isfinite(total))),"nonfinite trajectory")
            e,z,_=energies(u)
            if z>peak:peak=z;peak_t=t
            old=R
            while (4*R)**3<=1+peak:R*=2
            if R!=old:
                j=storage(u,R)-storage(u,old)
                require(j<=1e-10,"upward switch increased storage")
                jumps+=j;positive_jumps+=int(j>1e-10)
                switches.append(dict(t=t,old=old,new=R,jump=j,record_peak=peak))
            max_flux=max(max_flux,float(total[0]))
            max_energy_error=max(max_energy_error,abs(e-E0+float(total[3])))
            max_z_error=max(max_z_error,abs(z-Z0-float(total[4])))
            max_storage_error=max(max_storage_error,abs(storage(u,R)-f0-jumps-float(total[0])+float(total[1])))
        t=target;observe()
        if m%32==0:print("NS_RAMP33_PROGRESS",json.dumps(dict(n=n,t=t,steps=steps,Z=sample[-1]["Z"],peak=peak,tail=peak_tail)),flush=True)
    require(total[1]+1e-8>=2*nu*total[2],"integrated reserve failure")
    half=sample[16] if T>=.5 else None
    result=dict(scope="PERIODIC_GALERKIN_DIAGNOSTIC_ONLY",n=n,refine=refine,T=T,steps=steps,
                E0=E0,Z0=Z0,E_final=sample[-1]["E"],Z_final=sample[-1]["Z"],peak_Z=peak,peak_time=peak_t,
                Z_half=half["Z"] if half else None,first_sampled_crossing=first_cross,
                max_near_dealias_tail=peak_tail,switches=switches,positive_jumps=positive_jumps,
                max_signed_prefix_flux=max_flux,signed_flux=float(total[0]),H2_integral=float(total[2]),
                max_energy_error=max_energy_error,max_enstrophy_error=max_z_error,max_storage_error=max_storage_error,
                max_vortex_error=max(x["vortex_error"] for x in sample),
                actual_PDE_flux_bound="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    result.update(source=SOURCE, nu=nu, prefix_4={k:sample[128][k] for k in ("E","Z","record_peak","flux","H2_integral","tail")}, prefix_4_max_sampled_tail=max(s["tail"] for s in sample[:129]), prefix_4_max_sampled_flux=max(s["flux"] for s in sample[:129]))
    dump(out/"samples.json",sample);dump(out/"summary.json",result)
    print("NS_RAMP33_NUMERIC",json.dumps(result),flush=True)


def collect(root,out):
    expected=((64,1),(96,1),(96,2),(128,1))
    rows=[]
    for n,r in expected:
        p=root/("ns-ramp33-%d-%d"%(n,r))/"summary.json"
        s=json.loads(p.read_text())
        require(s["scope"]=="PERIODIC_GALERKIN_DIAGNOSTIC_ONLY" and (s["n"],s["refine"],s["T"])==(n,r,6)
                and s["source"]==SOURCE and s["nu"]==.01 and s["positive_jumps"]==0 and s["universal_regularity"]=="UNKNOWN","foreign summary")
        require(abs(s["E0"]-1.70375)<1e-12 and abs(s["Z0"]-4.76625)<1e-12,"source mismatch")
        rows.append(s)
    def rel(a,b):return abs(a-b)/max(1e-14,abs(b))
    def diff(a,b):
        return {k:rel(a[k],b[k]) for k in ("Z_final","peak_Z","H2_integral","signed_flux","max_signed_prefix_flux","E_final")}
    def prefix(a,b):
        return {k:rel(a["prefix_4"][k],b["prefix_4"][k]) for k in ("E","Z","record_peak","flux","H2_integral")}
    old={"E":.821739825004332,"Z":10.42045110210659,"record_peak":13.73852251161225,"flux":691.925163047174,"H2_integral":419.6335097569523}
    replay={k:rel(rows[0]["prefix_4"][k],v) for k,v in old.items()}
    td=diff(rows[1],rows[2]);sd=diff(rows[1],rows[3]);p4=prefix(rows[1],rows[3])
    a,b=rows[1],rows[3];ca,cb=a["first_sampled_crossing"],b["first_sampled_crossing"]
    compatible=bool(ca and cb and abs(sum(ca)/2-sum(cb)/2)<=.125)
    gates=dict(baseline_replay=max(replay.values())<=.005,
        temporal=max(td.values())<=.01,
        spatial=max(sd.values())<=.05 and max(p4.values())<=.05,
        high_tail=max(a["max_near_dealias_tail"],b["max_near_dealias_tail"])<=.05,
        crossing=compatible)
    result=dict(scope="FINITE_PERIODIC_REFINEMENT_ONLY",source=SOURCE,baseline_run=46833951431,
        baseline_replay=replay,time_refinement=td,space_refinement=sd,space_prefix_4=p4,gates=gates,
        sampled_crossing_qualified=all(gates.values()),rows=rows,
        finest_post4_flux_increment=b["signed_flux"]-b["prefix_4"]["flux"],
        finest_post4_H2_increment=b["H2_integral"]-b["prefix_4"]["H2_integral"],
        actual_PDE_flux_bound="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",result);print("NS_RAMP33_COLLECT",json.dumps(result),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mode",choices=("numeric","collect"),required=True)
    p.add_argument("--n",type=int,default=64);p.add_argument("--refine",type=int,default=1)
    p.add_argument("--root",type=Path);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    if a.mode=="numeric":numeric(a.out,a.n,a.refine,6.)
    else:require(a.root is not None,"missing artifact root");collect(a.root,a.out)
if __name__=="__main__":main()
