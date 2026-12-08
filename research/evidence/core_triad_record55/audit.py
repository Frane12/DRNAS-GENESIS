"""TRIAD-RECORD55: signed critical-transfer diagnostics on archived periodic fields.
Not a time integration, continuum enclosure, native SAT execution, or R3 proof.
"""
import csv, gc, hashlib, io, itertools, json, shutil, zipfile
from pathlib import Path
import numpy as np
from scipy import fft

OUT=Path("triad-record-output")
OUT.mkdir(exist_ok=True)
NU=.08
DIGEST="bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f"

def freq(n):
    k=fft.fftfreq(n,1/n)
    return [k[:,None,None],k[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]]

def member(z,name):
    names=[x for x in z.namelist() if x==name or x.endswith("/"+name)]
    assert len(names)==1,(name,names)
    return names[0]

def inner2(U,r,p,n):
    weights=np.ones(n//2+1); weights[1:-1]=2
    return sum(float(np.sum(abs(U[i])**2*r**p*weights))/n**6 for i in range(3))

def cubic(U,k,r,n):
    # All fields use strictly |k_i|<N/3: no cubic alias at the zero output.
    ir=lambda a:fft.irfftn(a,s=(n,)*3,axes=(-3,-2,-1),workers=2)
    u=ir(U)
    om=ir(np.stack([1j*(k[(i+1)%3]*U[(i+2)%3]-k[(i+2)%3]*U[(i+1)%3]) for i in range(3)]))
    lu=ir(U*r)
    # Integrate directly without an extra high-output projector: test fields
    # already have their exact high support.
    F=0.; Ezero=0.; Hzero=0.; absolute=0.; T=0.
    for i in range(3):
        j,l=(i+1)%3,(i+2)%3
        b=u[j]*om[l]-u[l]*om[j]
        term=lu[i]*b
        F+=2*float(np.mean(term))
        absolute+=2*float(np.mean(abs(term)))
        Ezero+=float(np.mean(u[i]*b))
        Hzero+=float(np.mean(om[i]*b))
        if n<=128:
            bm=u[j]*(om[l]-lu[l])/2-u[l]*(om[j]-lu[j])/2
            T+=float(np.mean((om[i]+lu[i])*bm/2))
    assert abs(Ezero)<=1e-8*max(1,absolute)
    assert abs(Hzero)<=1e-8*max(1,absolute)
    if n<=128:
        assert abs(F-4*T)<=1e-8*max(1,absolute),(F,T)
    return F,absolute,Ezero,Hzero,(4*T if n<=128 else None)

def diagnostics(U0,n,step,zref):
    ids=np.r_[0:n//2,256-n//2:256]
    U=np.array(U0[:,ids,:,:][:,:,ids,:][:,:,:,:n//2+1],copy=True)*(n/256)**3
    k=freq(n);r=np.sqrt(sum(x*x for x in k))
    mask=np.logical_and.reduce(np.broadcast_arrays(*[abs(x)<n/3 for x in k]))
    rawZ=inner2(U,r,2,n)/2
    rawK=inner2(U,r,1,n)
    U*=mask
    # Record solenoidal residual before and after the tiny numerical projection.
    div=sum(k[i]*U[i] for i in range(3))
    divrel=float(np.linalg.norm(div.ravel())/max(1.,np.sqrt(sum(float(np.sum(abs(U[i])**2*r*r)) for i in range(3)))))
    assert divrel<1e-6,divrel
    safe=np.where(r>0,r*r,1.)
    for i in range(3):U[i]-=k[i]*div/safe
    del div,safe
    K=inner2(U,r,1,n);D=inner2(U,r,3,n);Z=inner2(U,r,2,n)/2
    assert K>0 and D>0
    rows=[]
    for k0 in (0.,1.,2.,4.,8.):
        cut=k0*(1+Z/zref)**(1/3)
        V=U*(r>cut)
        KH=inner2(V,r,1,n);DH=inner2(V,r,3,n)
        F,ab,ez,hz,T4=cubic(V,k,r,n)
        row=dict(N=n,t=step*.001,nu=NU,cutoff_k0=k0,cutoff=cut,
                 Z=Z,K=K,D=D,KH=KH,DH=DH,raw_Z=rawZ,raw_K=rawK,
                 removed_Z_fraction=(rawZ-Z)/rawZ,removed_K_fraction=(rawK-K)/rawK,
                 divergence_relative=divrel,F_H=F,absolute_component_budget=ab,
                 energy_nonlinear_residual=ez,helicity_nonlinear_residual=hz,
                 four_T_H=T4,normalized_high_excess=(F-NU*D/2)/K,
                 normalized_core_excess_upper=F/K,
                 normalized_core_excess_lower=(F-NU*(DH+D)/4)/K,
                 scope="finite periodic snapshots; conditional core bracket uses TRIAD-CORE54 absorption")
        rows.append(row);print("TRIAD_RECORD",json.dumps(row),flush=True)
        del V;gc.collect()
    return rows

def controls():
    n=24;k=freq(n);r=np.sqrt(sum(x*x for x in k))
    p=[(3,0,0),(0,4,0),(-3,-4,0)]
    results=[]
    for signs in itertools.product((-1,1),repeat=3):
        U=np.zeros((3,n,n,n//2+1),complex)
        for v,s in zip(p,signs):
            a=np.array(v);h=np.array([0,0,1])+1j*s*np.cross(a,[0,0,1])/np.linalg.norm(a)
            for q,c in [(a,h),(-a,h.conj())]:U[:,q[0]%n,q[1]%n,0]=c*n**3
        F,ab,ez,hz,T4=cubic(U,k,r,n)
        if len(set(signs))==1:assert abs(F)<1e-8
        if signs==(1,1,-1):assert abs(F-16)<1e-8
        if signs==(-1,-1,1):assert abs(F+16)<1e-8
        results.append(dict(signs=signs,F_H=F,four_T_H=T4))
    (OUT/"controls.json").write_text(json.dumps(results,indent=2))
    return results

if __name__=="__main__":
    ctr=controls()
    print("TRIAD_CONTROLS_PASS",len(ctr),flush=True)
    with open("reference.zip","rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==DIGEST
    rows=[]
    with zipfile.ZipFile("reference.zip") as a:
        trace=list(csv.DictReader(io.StringIO(a.read(member(a,"mechanism256-output/trace.csv")).decode())))
        zref=float(trace[0]["Z"]);assert zref>0
        for step in (758,759,760):
            target=Path("checkpoint.npy")
            with a.open(member(a,f"mechanism256-output/state_{step:04d}.npy")) as src,target.open("wb") as dst:
                shutil.copyfileobj(src,dst)
            U0=np.load(target,mmap_mode="r");assert U0.shape==(3,256,256,129)
            for n in ((64,128,256) if step==759 else (64,128)):
                rows.extend(diagnostics(U0,n,step,zref))
            del U0;target.unlink();gc.collect()
    with (OUT/"trace.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (OUT/"summary.json").write_text(json.dumps(dict(source_run=47890474837,artifact=16103629912,sha256=DIGEST,
        controls=len(ctr),rows=len(rows),scope="snapshot diagnostics only; no temporal integral, no continuum certification",
        data=rows),indent=2))
    print("TRIAD_RECORD55_COMPLETE",len(rows),flush=True)
