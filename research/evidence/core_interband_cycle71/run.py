"""Research-only periodic Galerkin evolution; exact fixed-band and ramp balances.
Not native CORE, not a continuum proof."""
import argparse,csv,json,math
from pathlib import Path
import numpy as np
from scipy import fft
p=argparse.ArgumentParser()
p.add_argument("--n",type=int,required=True)
p.add_argument("--nu",type=float,required=True)
p.add_argument("--dt",type=float,required=True)
p.add_argument("--T",type=float,default=2.)
a=p.parse_args()
n,nu,dt,T=a.n,a.nu,a.dt,a.T
steps=round(T/dt);stride=round(.01/dt)
assert n%2==0 and nu>0 and abs(steps*dt-T)<1e-10 and abs(stride*dt-.01)<1e-10 and steps%stride==0
out=Path("result");out.mkdir(exist_ok=True)
axes=(-3,-2,-1)
f=fft.fftfreq(n,1/n)
k=np.array(np.broadcast_arrays(f[:,None,None],f[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]))
r2=np.sum(k*k,axis=0);r=np.sqrt(r2);safe=np.where(r2>0,r2,1.)
mask=np.all(abs(k)<n/3,axis=0);mask[0,0,0]=False
wt=np.ones(n//2+1);wt[1:-1]=2
def ft(u):return fft.rfftn(u,axes=axes,workers=2)
def ir(U):return fft.irfftn(U,s=(n,)*3,axes=axes,workers=2)
def cross(u,v):return np.cross(u,v,axisa=0,axisb=0,axisc=0)
def project(U):return (U-k*np.sum(k*U,axis=0)/safe)*mask
def curl(U):return 1j*cross(k,U)
def nonlinear(U):return project(ft(cross(ir(U),ir(curl(U)))))
def rhs(U):return nonlinear(U)-nu*r2*U
def spectral(U,V):return np.sum(np.real(np.conj(U)*V),axis=0)*wt/n**6
def integral(A,w=1):return float(np.sum(A*w))
def initial():
    x=2*np.pi*np.arange(n)/n
    u=np.empty((3,n,n,n))
    u[0]=-1.2*np.sin(x)[None,None,:]
    u[1]=-4*np.sin(x)[:,None,None]
    u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
    return project(ft(u))
cuts=(0,2,4,8,12,16)
def measure(U,t):
    N=nonlinear(U)
    e=spectral(U,U);b=spectral(U,N);net=b-nu*r2*e
    E=integral(e)/2;K=integral(e,r);Z=integral(e,r2)/2
    assert abs(integral(b))<=1e-9*max(1.,integral(abs(b)))
    row=dict(t=t,E=E,K=K,Z=Z,D=integral(e,r**3),Q=integral(e,r**4),
             Edot=integral(net),Kdot=2*integral(net,r),Zdot=integral(net,r2),
             tailQ=integral(e,r**4*(r>=n/4))/max(1e-30,integral(e,r**4)),
             tailD=integral(e,r**3*(r>=n/4))/max(1e-30,integral(e,r**3)),
             div=float(np.linalg.norm(np.sum(k*U,axis=0).ravel())/max(1.,np.linalg.norm((U*r).ravel()))),
             CFL=dt*n/(2*np.pi)*float(np.max(np.linalg.norm(ir(U),axis=0))))
    # Exact discrete layer-cake identity by sorting distinct radii.
    rr,inv=np.unique(r,return_inverse=True)
    byrad=np.bincount(inv.ravel(),weights=net.ravel(),minlength=len(rr))
    tail=np.cumsum(byrad[::-1])[::-1]
    layer=2*float(np.sum(np.diff(rr)*tail[1:]))
    row["layer_error"]=layer-row["Kdot"]
    assert abs(row["layer_error"])<=1e-8*max(1.,abs(row["Kdot"]))
    for q in cuts:
        high=r>q;H=U*high
        eh=integral(e,high)/2;kh=integral(e,r*high);zh=integral(e,r2*high)/2
        pi=integral(b,high);x=integral(e,r2*high)
        ramp=np.maximum(r-q,0)
        Fs=2*integral(spectral(H,nonlinear(H)),r)
        F=2*integral(b,r*high);Fcross=F-Fs
        diss=2*nu*integral(e,r**3*high)
        vals=dict(EH=eh,KH=kh,ZH=zh,Pi=pi,lossE=nu*x,EHdot=pi-nu*x,
                  KHdot=F-diss,ZHdot=integral(net,r2*high),
                  Fself=Fs,Fcross=Fcross,lossK=diss,
                  J=integral(e,ramp),Jdot=2*integral(net,ramp),
                  Jproduction=2*integral(b,ramp),Jloss=2*nu*integral(e,r2*ramp))
        assert abs(kh-(vals["J"]+2*q*eh))<=1e-8*max(1.,kh)
        assert abs(vals["KHdot"]-(vals["Jdot"]+2*q*vals["EHdot"]))<=1e-8*max(1.,abs(vals["KHdot"]))
        row.update({f"q{q}_{key}":v for key,v in vals.items()})
    return row
# Nonlinear zero control on a single shear.
u=np.zeros((3,n,n,n));u[1]=np.sin(2*np.pi*np.arange(n)/n)[:,None,None]
assert np.max(abs(nonlinear(project(ft(u)))))<1e-8*n**3
del u
U=initial();rows=[]
for j in range(steps+1):
    if j%stride==0:
        row=measure(U,j*dt);rows.append(row)
        assert row["CFL"]<.8 and row["div"]<1e-8 and np.isfinite(row["K"])
        if j%(10*stride)==0:print("INTERBAND_CYCLE71",json.dumps(row),flush=True)
    if j==steps:break
    b1=rhs(U);b2=rhs(U+dt*b1/2);b3=rhs(U+dt*b2/2);b4=rhs(U+dt*b3)
    U=project(U+dt*(b1+2*b2+2*b3+b4)/6)
t=np.array([r["t"] for r in rows])
def col(k):return np.array([r[k] for r in rows])
def area(v,tt=t):return float(np.sum((v[:-1]+v[1:])*.5*np.diff(tt)))
def stats(v):
    pref=np.r_[0,np.cumsum((v[:-1]+v[1:])*.5*np.diff(t))]
    return dict(signed=area(v),positive=area(np.maximum(v,0)),negative=area(np.minimum(v,0)),
                peak_prefix=float(max(pref)),max=float(max(v)),min=float(min(v)),
                positive_samples=int(sum(v>1e-10)),downcross=int(sum((v[:-1]>1e-10)&(v[1:]<=1e-10))),
                upcross=int(sum((v[:-1]<=1e-10)&(v[1:]>1e-10))))
def budget(y,d):
    v=col(d);delta=float(col(y)[-1]-col(y)[0])
    return dict(delta=delta,defect=delta-area(v),coarse=area(v[::2],t[::2]),**stats(v))
summary=dict(scope="periodic finite-mode trajectory and sampled time quadrature; no continuum proof",
    N=n,nu=nu,dt=dt,T=T,samples=len(rows),E=budget("E","Edot"),K=budget("K","Kdot"),Z=budget("Z","Zdot"),
    K_initial=rows[0]["K"],K_peak=float(max(col("K"))),K_peak_t=float(t[np.argmax(col("K"))]),
    Z_peak=float(max(col("Z"))),Z_peak_t=float(t[np.argmax(col("Z"))]),
    maxTailQ=float(max(col("tailQ"))),maxTailD=float(max(col("tailD"))),
    max_layer_error=float(max(abs(col("layer_error")))),maxCFL=float(max(col("CFL"))),cuts={})
for q in cuts:
    p=f"q{q}_"
    summary["cuts"][str(q)]={key:budget(p+y,p+d) for key,y,d in
       (("E","EH","EHdot"),("K","KH","KHdot"),("Z","ZH","ZHdot"),("ramp","J","Jdot"))}
    summary["cuts"][str(q)].update({key:stats(col(p+key)) for key in ("Pi","lossE","Fself","Fcross","lossK","Jproduction","Jloss")})
with (out/"trace.csv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(out/"summary.json").write_text(json.dumps(summary,indent=2))
print("INTERBAND_CYCLE71_SUMMARY",json.dumps(summary),flush=True)
