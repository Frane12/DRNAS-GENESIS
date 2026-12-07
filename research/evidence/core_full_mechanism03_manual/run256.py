"""Periodic T^3, rotational Galerkin RK4, strict 2/3 cut, double precision.
Large run: half-complex transforms, streaming 384^3 global diagnostics.
No claim of continuum validation or universal regularity."""
import sys, os, json, csv, gc, resource
from pathlib import Path
import numpy as np
from scipy import fft
N=int(sys.argv[1]) if len(sys.argv)>1 else 256
dt=float(sys.argv[2]) if len(sys.argv)>2 else .001
nu=.08
out=Path("mechanism256-output");out.mkdir(exist_ok=True)
axes=(-3,-2,-1)
def ks(n):
    k=fft.fftfreq(n,1/n)
    return (k[:,None,None],k[None,:,None],fft.rfftfreq(n,1/n)[None,None,:])
K=ks(N); q=sum(k*k for k in K); safe=np.where(q>0,q,1)
mask=np.logical_and(np.logical_and(abs(K[0])<N/3,abs(K[1])<N/3),abs(K[2])<N/3)
weight=np.ones(N//2+1);weight[1:-1]=2
def ft(a): return fft.rfftn(a,axes=axes,workers=2)
def ir(a,n=N): return fft.irfftn(a,s=(n,n,n),axes=axes,workers=2)
def project(U):
    d=sum(K[i]*U[i] for i in range(3))/safe
    for i in range(3): U[i]-=K[i]*d
    U*=mask
    return U
def curl(U):
    return [1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)]
def inner(U,V,k2=1):
    return sum(float(np.sum(np.real(np.conj(U[i])*V[i])*k2*weight,dtype=np.float64)) for i in range(3))/N**6
def rhs(U,measure=False):
    u=ir(U); w=np.array([ir(a) for a in curl(U)])
    vmax=sum(float(np.max(abs(a))) for a in u) if measure else 0
    R=np.empty_like(U)
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        R[i]=ft(u[j]*w[k]-u[k]*w[j])
    del u,w
    project(R)
    for i in range(3): R[i]-=nu*q*U[i]
    return R,vmax
x=2*np.pi*np.arange(N)/N
u=np.empty((3,N,N,N))
u[0]=-1.2*np.sin(x)[None,None,:]
u[1]=-4*np.sin(x)[:,None,None]
u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
U=project(ft(u));del u
rows=[];cross=None;prev=None;states=[]
steps=round(.85/dt)
def save_state(j,U):
    p=out/f"state_{j:04d}.npy"
    np.save(p,U);return str(p)
with (out/"trace.csv").open("w",buffering=1) as f:
    fields=["t","E","Z","Q","P","F","tail_fraction","cfl","divergence_l2"]
    wr=csv.DictWriter(f,fieldnames=fields);wr.writeheader()
    for j in range(steps+1):
        R,vmax=rhs(U,True)
        E=.5*inner(U,U);Z=.5*inner(U,U,q);Q=inner(U,U,q*q);F=inner(U,R,q)
        tail=inner(U,U,q>=((N/4)**2))/(2*E)
        div=sum(K[i]*U[i] for i in range(3))
        divnorm=float(np.sqrt(np.sum(abs(div)**2*weight)/N**6));del div
        m=dict(t=j*dt,E=E,Z=Z,Q=Q,P=F+nu*Q,F=F,tail_fraction=tail,cfl=dt*vmax/(2*np.pi/N),divergence_l2=divnorm)
        rows.append(m);wr.writerow(m)
        if cross is None and j and rows[-2]["F"]>0>=F:
            cross=j;states=[(j-1,save_state(j-1,prev)),(j,save_state(j,U))]
            print("crossing",m,flush=True)
        if cross is None:
            prev=U.copy()
        elif j==cross+1: states.append((j,save_state(j,U)));prev=None
        if j%50==0:
            print("step",j,m,"peak_RSS_KiB",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
        if not np.isfinite(F) or m["cfl"]>0.8: raise RuntimeError("nonfinite or excessive CFL")
        if j==steps: break
        # classical RK4, streaming stages
        accum=R.copy()
        V=U+(.5*dt)*R;del R
        R,_=rhs(V);del V
        accum+=2*R;V=U+(.5*dt)*R;del R
        R,_=rhs(V);del V
        accum+=2*R;V=U+dt*R;del R
        R,_=rhs(V);del V
        accum+=R;del R
        U+=dt/6*accum;del accum
        project(U)
if not states: states=[(steps,save_state(steps,U))]
peak=None if cross is None else rows[cross-1]["t"]+dt*rows[cross-1]["F"]/(rows[cross-1]["F"]-rows[cross]["F"])
energy_res=max(abs((b["E"]-a["E"])/dt+nu*(a["Z"]+b["Z"])) for a,b in zip(rows,rows[1:]))
summary=dict(N=N,dt=dt,nu=nu,first_peak=peak,energy_residual=energy_res,
    max_tail=max(a["tail_fraction"] for a in rows),max_cfl=max(a["cfl"] for a in rows),
    checkpoints=states,scope="periodic reference calculation; R3 UNKNOWN",diagnostics_status="pending",
    not_run=["moving core geometry and flux","local and far pressure split","family and viscosity sweep","independent native certificates"])
(out/"summary.json").write_text(json.dumps(summary,indent=2));print(json.dumps(summary),flush=True)
del U,R if False else U
