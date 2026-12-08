"""Fixed-band actual Galerkin transfer from archived periodic fields; no PDE rerun."""
import csv, gc, hashlib, io, json, shutil, zipfile
from pathlib import Path
import numpy as np
from scipy import fft
from research.evidence.core_triad_record55.audit import freq, inner2, member

DIGEST="bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f"
NU=.08
OUT=Path("interband70-output"); OUT.mkdir(exist_ok=True)
CUTS=(2.,4.,8.,12.)
def diagnostics(U0,n,t):
    n0=U0.shape[1];ids=np.r_[0:n//2,n0-n//2:n0]
    U=np.array(U0[:,ids,:,:][:,:,ids,:][:,:,:,:n//2+1],copy=True)*(n/n0)**3
    k=freq(n);r=np.sqrt(sum(x*x for x in k));r2=r*r
    mask=np.logical_and.reduce(np.broadcast_arrays(*[abs(x)<n/3 for x in k]))
    U*=mask
    div=sum(k[i]*U[i] for i in range(3));safe=np.where(r2>0,r2,1)
    divrel=float(np.linalg.norm(div.ravel())/max(1.,np.sqrt(sum(float(np.sum(abs(U[i])**2*r2)) for i in range(3)))))
    assert divrel<1e-6
    for i in range(3):U[i]-=k[i]*div/safe
    del div,safe
    ir=lambda a:fft.irfftn(a,s=(n,)*3,axes=(-3,-2,-1),workers=2)
    def physcurl(A):
        return np.stack([ir(1j*(k[(i+1)%3]*A[(i+2)%3]-k[(i+2)%3]*A[(i+1)%3])) for i in range(3)])
    u=ir(U);om=physcurl(U)
    weights=np.ones(n//2+1);weights[1:-1]=2
    def norms(A):
        return [inner2(A,r,p,n) for p in (0,1,2,3,4)]
    whole=norms(U)
    rows=[]
    for q in CUTS:
        H=U*(r>q);h=ir(H);oh=physcurl(H);high=norms(H)
        # 0: low×curl low, 1: low×curl high, 2: high×curl low, 3: high×curl high.
        # Test in high output against w, Lambda w, Lambda^2 w.
        # Each test is solenoidal so Leray projection drops exactly from pairing.
        parts=np.zeros((4,3));full=np.zeros(3);lowE=0.
        for i in range(3):
            j,l=(i+1)%3,(i+2)%3
            hj,hl=h[j],h[l];oj,ol=oh[j],oh[l]
            vj,vl=u[j]-hj,u[l]-hl;pj,pl=om[j]-oj,om[l]-ol
            terms=(vj*pl-vl*pj,vj*ol-vl*oj,hj*pl-hl*pj,hj*ol-hl*oj)
            allterm=u[j]*om[l]-u[l]*om[j]
            tests=(h[i],ir(H[i]*r),ir(H[i]*r2))
            for z,field in enumerate(tests):
                for b,term in enumerate(terms):parts[b,z]+=float(np.mean(field*term))
                full[z]+=float(np.mean(field*allterm))
            lowE+=float(np.mean((u[i]-h[i])*allterm))
            del terms,allterm,tests,vj,vl,pj,pl
        err=float(np.max(abs(parts.sum(axis=0)-full)))
        assert err<=1e-8*max(1.,float(np.max(abs(parts))),float(np.max(abs(full))))
        assert abs(full[0]+lowE)<1e-8*max(1.,abs(full[0]),abs(lowE))
        assert abs(parts[3,0])<1e-8*max(1.,abs(full[0]))
        # E_H'=Pi-ν X_H, K_H'=2<Λw,N>-2νD_H, Z_H'=<Λ²w,N>-νQ_H.
        row=dict(N=n,t=t,nu=NU,cutoff=q,divergence_relative=divrel,whole=whole,
                 E_H=high[0]/2,K_H=high[1],Z_H=high[2]/2,D_H=high[3],Q_H=high[4],
                 parts=parts.tolist(),energy_flux=float(full[0]),energy_low_flux=lowE,
                 E_Hdot=float(full[0]-NU*high[2]),K_Hdot=float(2*full[1]-2*NU*high[3]),
                 Z_Hdot=float(full[2]-NU*high[4]),F_self=float(2*parts[3,1]),
                 F_cross=float(2*parts[:3,1].sum()),F_actual=float(2*full[1]),
                 Z_self=float(parts[3,2]),Z_cross=float(parts[:3,2].sum()),reconstruction=err)
        rows.append(row);print("INTERBAND70",json.dumps(row),flush=True)
        del H,h,oh;gc.collect()
    del U,u,om;gc.collect()
    return rows
def smoke():
    n=24;x=np.arange(n)*2*np.pi/n;u=np.zeros((3,n,n,n))
    u[1]=-np.sin(x)[:,None,None]
    u[2]=np.sin(x)[None,:,None]+np.sin(x[:,None]+x[None,:])[:,:,None]
    U=fft.rfftn(u,axes=(-3,-2,-1))
    # For q=2 all modes absent: all output pairings vanish.
    rows=diagnostics(U,n,-1.)
    assert all(abs(z["F_actual"])<1e-10 for z in rows)
    # Nontrivial cross-band reference: low advector feeds high vertical component.
    # Reuse field shifted to integer wavenumbers 2,3, sqrt(13) in x,y.
    u[1]=-np.sin(2*x)[:,None,None]
    u[2]=np.sin(3*x)[None,:,None]+np.sin(2*x[:,None]+3*x[None,:])[:,:,None]
    rows=diagnostics(fft.rfftn(u,axes=(-3,-2,-1)),n,-2.)
    assert abs(rows[0]["F_cross"])>1e-6
    assert abs(rows[0]["F_self"])<1e-8
if __name__=="__main__":
    smoke()
    with open("reference.zip","rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==DIGEST
    rows=[]
    with zipfile.ZipFile("reference.zip") as a:
        times=[(s*.001,f"mechanism256-output/state_{s:04d}.npy") for s in (758,759,760)]
        try:
            latest=json.loads(a.read(member(a,"mechanism256-output/latest.json")))
            if abs(float(latest["t"])-.85)<1e-8:
                times.append((float(latest["t"]),"mechanism256-output/latest.npy"))
        except (AssertionError,KeyError):pass
        for t,name in times:
            path=Path("checkpoint.npy")
            with a.open(member(a,name)) as src,path.open("wb") as dst:shutil.copyfileobj(src,dst)
            U0=np.load(path,mmap_mode="r");assert U0.shape==(3,256,256,129)
            for n in ((64,128,256) if abs(t-.759)<1e-8 else (64,128)):
                rows.extend(diagnostics(U0,n,t))
            del U0;path.unlink();gc.collect()
    # Coarse-grid central difference compares the archived trajectory's band norms
    # to the truncated diagnostic RHS; includes omitted-mode and time errors.
    differences=[]
    for n in (64,128):
        for q in CUTS:
            a,b,c=[next(x for x in rows if x["N"]==n and x["cutoff"]==q and abs(x["t"]-t)<1e-9) for t in (.758,.759,.760)]
            d={key:(c[key]-a[key])/.002-b[key+"dot"] for key in ("E_H","K_H","Z_H")}
            differences.append(dict(N=n,cutoff=q,residual=d))
    (OUT/"summary.json").write_text(json.dumps(dict(source_run=47890474837,artifact=16103629912,sha256=DIGEST,
        rows=rows,differences=differences,scope="fixed-band periodic snapshot diagnostic; truncated RHS outside full N256; no time integral"),indent=2))
    print("INTERBAND70_COMPLETE",len(rows),json.dumps(differences),flush=True)
