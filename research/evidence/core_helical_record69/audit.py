"""Research-only: exact finite truncated helical triad enumeration, archived fields.
No PDE evolution, native SAT certificate, or R3 continuum conclusion.
"""
import csv, gc, hashlib, io, json, shutil, zipfile
from pathlib import Path
import numpy as np
from numba import njit
from scipy import fft
from research.evidence.core_triad_record55.audit import cubic, freq, inner2, member

DIGEST="bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f"
OUT=Path("helical-record69-output"); OUT.mkdir(exist_ok=True)
CUTS=np.array([0.,2.,4.,8.])
EDGES=np.array([0.,.01,.05,.1,.25,.5,1.,2.000000001])

@njit
def det(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])

@njit
def triads(ks,rr,H,lookup,R,cuts,edges):
    signed=np.zeros((len(cuts),3,len(edges)-1))
    absolute=np.zeros_like(signed)
    counts=np.zeros(signed.shape,np.int64)
    same=0.
    for i in range(len(ks)):
        a=rr[i];p=ks[i]
        for j in range(i+1,len(ks)):
            b=rr[j];q=ks[j]
            x=-p[0]-q[0];y=-p[1]-q[1];z=-p[2]-q[2]
            if abs(x)>R or abs(y)>R or abs(z)>R:continue
            k=lookup[x+R,y+R,z+R]
            if k<=j:continue
            c=rr[k];m=min(a,b,c);M=max(a,b,c)
            cx=p[1]*q[2]-p[2]*q[1];cy=p[2]*q[0]-p[0]*q[2];cz=p[0]*q[1]-p[1]*q[0]
            area=np.sqrt(float(cx*cx+cy*cy+cz*cz))
            if area==0.:continue
            alpha=area/(m*M)
            for s in range(2):
                for t in range(2):
                    for v in range(2):
                        if s==t and t==v:continue
                        sa=(2*s-1)*a;sb=(2*t-1)*b;sc=(2*v-1)*c
                        coef=a*(sc-sb)+b*(sa-sc)+c*(sb-sa)
                        val=2*coef*det(H[i,s],H[j,t],H[k,v]).real
                        if s==t:aa,bb,cc=a,b,c
                        elif s==v:aa,bb,cc=a,c,b
                        else:aa,bb,cc=b,c,a
                        beta=abs(aa-bb)*max(0.,aa+bb-cc)/(aa*bb)
                        J=alpha*beta
                        if cc>=max(aa,bb):branch=2
                        elif cc<=min(aa,bb):branch=0
                        else:branch=1
                        assert J<=2.000000001
                        bi=0
                        while bi+1<len(edges)-1 and J>=edges[bi+1]:bi+=1
                        for ci in range(len(cuts)):
                            if m>cuts[ci]:
                                signed[ci,branch,bi]+=val
                                absolute[ci,branch,bi]+=abs(val)
                                counts[ci,branch,bi]+=1
    return signed,absolute,counts

def field_coeff(U,R):
    ks=np.array([(x,y,z) for x in range(-R,R+1) for y in range(-R,R+1) for z in range(-R,R+1)
                 if 0<x*x+y*y+z*z<=R*R],np.int64)
    a=np.empty((len(ks),3),complex)
    n=U.shape[1]
    for i,(x,y,z) in enumerate(ks):
        a[i]=U[:,x%n,y%n,z] if z>=0 else U[:,(-x)%n,(-y)%n,-z].conj()
    a/=n**3
    r=np.linalg.norm(ks,axis=1)
    div=np.sum(a*ks,axis=1)
    assert np.linalg.norm(div)<=1e-6*max(1.,np.linalg.norm(a*r[:,None]))
    a-=ks*(div/(r*r))[:,None]
    curl=1j*np.cross(ks,a)/r[:,None]
    H=np.stack(((a-curl)/2,(a+curl)/2),axis=1)
    lookup=np.full((2*R+1,)*3,-1,np.int64)
    lookup[tuple((ks+R).T)]=np.arange(len(ks))
    return ks,r,a,H,lookup

def direct(U,R,step):
    ks,r,a,H,lookup=field_coeff(U,R)
    signed,absolute,counts=triads(ks,r,H,lookup,R,CUTS,EDGES)
    n=48; k=freq(n);rad=np.sqrt(sum(x*x for x in k))
    V=np.zeros((3,n,n,n//2+1),complex)
    for p,b in zip(ks,a):
        x,y,z=p
        if z>=0:V[:,x%n,y%n,z]=b*n**3
    rows=[]
    for i,q in enumerate(CUTS):
        if q>=R:continue
        W=V*(rad>q)
        ref=cubic(W,k,rad,n)[0]
        directF=float(signed[i].sum())
        err=abs(ref-directF)
        assert err<=1e-8*max(1.,abs(ref),float(absolute[i].sum())),(step,R,q,ref,directF)
        row=dict(step=step,R=R,cutoff=q,K=inner2(W,rad,1,n),D=inner2(W,rad,3,n),
                 F=directF,F_fft=ref,error=err,signed=signed[i].tolist(),
                 absolute=absolute[i].tolist(),counts=counts[i].tolist())
        rows.append(row);print("HELICAL_RECORD69",json.dumps(row),flush=True)
    return rows

def full_shells(U,step):
    n=U.shape[1]; assert n==256
    f=fft.fftfreq(n,1/n);z=fft.rfftfreq(n,1/n)[None,None,:]
    weights=np.ones(n//2+1);weights[1:-1]=2
    acc=np.zeros((9,2,3))
    for lo in range(0,n,8):
        x=f[lo:lo+8,None,None];y=f[None,:,None]
        k=np.stack(np.broadcast_arrays(x,y,z),axis=-1)
        r=np.linalg.norm(k,axis=-1)
        mask=(r>0)&np.all(abs(k)<n/3,axis=-1)
        a=np.moveaxis(np.asarray(U[:,lo:lo+8]),0,-1).copy()/n**3
        safe=np.where(r>0,r,1)
        a-=k*(np.sum(k*a,axis=-1)/(safe*safe))[...,None]
        curl=1j*np.cross(k,a)/safe[...,None]
        shell=np.floor(np.log2(np.maximum(r,1))).astype(int)
        for s in range(2):
            h=(a+(2*s-1)*curl)/2
            e=np.sum(abs(h)**2,axis=-1)*weights*mask
            for j in range(9):
                b=e*(shell==j)
                for kpow in range(3):
                    acc[j,s,kpow]+=float(np.sum(b*r**(2*kpow+1)))
    row=dict(step=step,full_shell_K_D_H5=acc.tolist(),K=float(acc[:,:,0].sum()),D=float(acc[:,:,1].sum()))
    print("HELICAL_FULL_SHELLS69",json.dumps(row),flush=True)
    return row

def control():
    n=24;U=np.zeros((3,n,n,n//2+1),complex)
    for p,s in zip(((3,0,0),(0,4,0),(-3,-4,0)),(1,1,-1)):
        p=np.array(p);h=np.array([0,0,1])+1j*s*np.cross(p,[0,0,1])/np.linalg.norm(p)
        for q,b in ((p,h),(-p,h.conj())):U[:,q[0]%n,q[1]%n,0]=b*n**3
    result=direct(U,6,-1)
    assert abs(result[0]["F"]-16)<1e-8
    return result

if __name__=="__main__":
    control()
    with open("reference.zip","rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==DIGEST
    rows=[];full=[]
    with zipfile.ZipFile("reference.zip") as a:
        for step in (758,759,760):
            target=Path("checkpoint.npy")
            with a.open(member(a,f"mechanism256-output/state_{step:04d}.npy")) as src,target.open("wb") as dst:
                shutil.copyfileobj(src,dst)
            U=np.load(target,mmap_mode="r");assert U.shape==(3,256,256,129)
            full.append(full_shells(U,step))
            for R in ((6,10,14) if step==759 else (6,10)):
                rows.extend(direct(U,R,step))
            del U;target.unlink();gc.collect()
    for row in rows:
        f=next(x for x in full if x["step"]==row["step"])
        row["fraction_K_full"]=row["K"]/f["K"];row["fraction_D_full"]=row["D"]/f["D"]
    (OUT/"summary.json").write_text(json.dumps(dict(source_run=47890474837,artifact=16103629912,sha256=DIGEST,
        branch_order=["opposite-smallest","opposite-middle","opposite-largest"],edges=EDGES.tolist(),full=full,rows=rows,
        scope="full spectral shell norms; exact enumeration only on truncated finite periodic snapshots; no temporal integral"),indent=2))
    print("HELICAL_RECORD69_COMPLETE",len(rows),flush=True)
