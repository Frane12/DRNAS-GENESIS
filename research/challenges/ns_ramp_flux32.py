#!/usr/bin/env python3
"""RAMP32: exact finite weight controls and independent long periodic diagnostics."""
import argparse
import copy
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

SCOPE="RAMP_WEIGHT_FINITE_ALGEBRA_ONLY"
RADII=(Q(1,2),Q(1),Q(2))
RATIOS=(Q(0),Q(1,2),Q(1),Q(5,4),Q(2),Q(4),Q(8))

def require(ok,msg):
    if not ok: raise ValueError(msg)
def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+"\n")
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def ramp(x,r):return max(Q(0),x-r*r)
def sharp(x,r):return x if x>r*r else Q(0)
def row(r,i,j):
    x,y=RATIOS[i]*r*r,RATIOS[j]*r*r
    a,b=ramp(x,r),ramp(y,r)
    return dict(scope=SCOPE,r=str(r),i=i,j=j,x=str(x),y=str(y),a=str(a),b=str(b),
                delta=str(abs(a-b)),bound=str(abs(x-y)),sharp_delta=str(abs(sharp(x,r)-sharp(y,r))),
                next_a=str(ramp(x,2*r)),next_b=str(ramp(y,2*r)),
                hard_x=str(sharp(x,2*r)),hard_y=str(sharp(y,2*r)))
def replay(v):
    require(v["scope"]==SCOPE,"foreign scope")
    r=Q(v["r"]);i,j=v["i"],v["j"]
    require(r in RADII and type(i) is int and type(j) is int and 0<=i<len(RATIOS) and 0<=j<len(RATIOS),"source drift")
    x,y=RATIOS[i]*r*r,RATIOS[j]*r*r
    a,b=x-min(x,r*r),y-min(y,r*r)
    c,d=x-min(x,4*r*r),y-min(y,4*r*r)
    h1=x if x>4*r*r else Q(0)
    h2=y if y>4*r*r else Q(0)
    e1=x if x>r*r else Q(0)
    e2=y if y>r*r else Q(0)
    require(v==dict(scope=SCOPE,r=str(r),i=i,j=j,x=str(x),y=str(y),a=str(a),b=str(b),
        delta=str(abs(a-b)),bound=str(abs(x-y)),sharp_delta=str(abs(e1-e2)),
        next_a=str(c),next_b=str(d),hard_x=str(h1),hard_y=str(h2)),"weight replay")
    require(abs(a-b)<=abs(x-y) and c<=a and d<=b and 3*h1<=4*a and 3*h2<=4*b,"analytic fixture violation")

def exact(out,arithmetic_only):
    rows=[row(r,i,j) for r in RADII for i in range(len(RATIOS)) for j in range(len(RATIOS))]
    p=out/"candidates.json";dump(p,dict(scope=SCOPE,rows=rows));rows=json.loads(p.read_text())["rows"]
    for v in rows:replay(v)
    bads=[]
    for field,val in (("scope","PDE"),("r","7"),("i",-1),("a","999"),("delta","999"),("bound","999"),("next_a","999"),("hard_y","999")):
        v=copy.deepcopy(rows[1]);v[field]=val;bads.append(v)
    for v in bads:
        try:replay(v)
        except (ValueError,TypeError,KeyError):pass
        else:raise ValueError("tamper accepted")
    tests=(
        ("ramp_lipschitz_violation",lambda v:Q(v["delta"])>Q(v["bound"]),"UNSAT"),
        ("sharp_crossing_violation",lambda v:Q(v["sharp_delta"])>Q(v["bound"]),"SAT"),
        ("hard_tail_domination_violation",lambda v:3*Q(v["hard_x"])>4*Q(v["a"]) or 3*Q(v["hard_y"])>4*Q(v["b"]),"UNSAT"),
        ("upward_switch_violation",lambda v:Q(v["next_a"])>Q(v["a"]) or Q(v["next_b"])>Q(v["b"]),"UNSAT"),
        ("strict_crossing_gain",lambda v:Q(v["delta"])>0 and Q(v["sharp_delta"])>Q(v["delta"]),"SAT"),
    )
    decisions={}
    for name,pred,want in tests:
        pool={i+1 for i,v in enumerate(rows) if pred(v)}
        require(("SAT" if pool else "UNSAT")==want,"unexpected pool")
        if not arithmetic_only:
            import ns_sat_r3_cover07 as core
            decisions[name]=core.native(out,name,rows,pool,want)
    result=dict(scope=SCOPE,catalog=len(rows),tamper_rejected=len(bads),decisions=decisions,
        catalog_sha256=sha(p),actual_PDE_flux_bound="UNKNOWN",universal_regularity="UNKNOWN",
        registered_nhc_certificate=False)
    dump(out/"summary.json",result);print("NS_RAMP32_EXACT",json.dumps(result),flush=True)

def numeric(out,n,refine,T):
    import numpy as np
    # volume-normalized T3, exactly the CLOSURE29 concentrated initial datum.
    require(n in (32,48,64) and refine in (1,2) and T>0 and T*32==int(T*32),"bad profile")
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
            require(dt>1e-12 and steps<12000,"time-step budget exhausted")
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
        if m%32==0:print("NS_RAMP32_PROGRESS",json.dumps(dict(n=n,t=t,steps=steps,Z=sample[-1]["Z"],peak=peak,tail=peak_tail)),flush=True)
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
    dump(out/"samples.json",sample);dump(out/"summary.json",result)
    print("NS_RAMP32_NUMERIC",json.dumps(result),flush=True)

def collect(root,out):
    expected=((32,1),(32,2),(48,1),(64,1))
    rows=[]
    for n,r in expected:
        p=root/("ns-ramp32-%d-%d"%(n,r))/"summary.json"
        s=json.loads(p.read_text())
        require(s["scope"]=="PERIODIC_GALERKIN_DIAGNOSTIC_ONLY" and (s["n"],s["refine"],s["T"])==(n,r,4)
                and s["universal_regularity"]=="UNKNOWN" and s["positive_jumps"]==0,"foreign summary")
        rows.append(s)
    def diff(a,b):
        return {k:abs(a[k]-b[k])/max(1e-14,abs(b[k])) for k in ("Z_half","Z_final","peak_Z","H2_integral","signed_flux")}
    td=diff(rows[0],rows[1]);sd=diff(rows[2],rows[3])
    a,b=rows[2],rows[3];ca,cb=a["first_sampled_crossing"],b["first_sampled_crossing"]
    compatible=bool(ca and cb and abs(sum(ca)/2-sum(cb)/2)<=.125)
    qualified=compatible and sd["peak_Z"]<=.05 and sd["Z_final"]<=.05 and max(a["max_near_dealias_tail"],b["max_near_dealias_tail"])<=.05
    # No hard failure for poor spatial convergence: report unresolved.
    result=dict(scope="FINITE_PERIODIC_REFINEMENT_ONLY",time_refinement=td,space_refinement=sd,
                sampled_crossing_qualified=qualified,crossings=[s["first_sampled_crossing"] for s in rows],
                finest_peak=b["peak_Z"],finest_peak_time=b["peak_time"],finest_Z_half=b["Z_half"],
                closure29_Z_half_reference=6.372019867245729,
                finest_tail=b["max_near_dealias_tail"],actual_PDE_flux_bound="UNKNOWN",
                universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",result);print("NS_RAMP32_COLLECT",json.dumps(result),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mode",choices=("exact","numeric","collect"),required=True)
    p.add_argument("--n",type=int,default=32);p.add_argument("--refine",type=int,default=1)
    p.add_argument("--T",type=float,default=4);p.add_argument("--root",type=Path)
    p.add_argument("--arithmetic-only",action="store_true");a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    if a.mode=="exact":exact(a.out,a.arithmetic_only)
    elif a.mode=="numeric":numeric(a.out,a.n,a.refine,a.T)
    else:require(a.root is not None,"missing artifact root");collect(a.root,a.out)
if __name__=="__main__":main()
