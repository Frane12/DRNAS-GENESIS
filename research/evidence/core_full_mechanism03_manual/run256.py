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
        if j%100==0 or j==steps:
            checkpoint=out/"latest.tmp.npy"
            np.save(checkpoint,U)
            checkpoint.replace(out/"latest.npy")
            (out/"latest.json").write_text(json.dumps(dict(N=N,dt=dt,nu=nu,t=j*dt,step=j,normalization="numpy/scipy unnormalized rFFT; T3 2pi; float64/complex128",initial_family="reference-300")))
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
del U,R
prev=None
gc.collect()
# Stream padded diagnostics at the closest sampled crossing, in float64.
# 3/2 padding is sufficient for these spatial integrals with strict 2/3 cut.
M=3*N//2
L=ks(M)
qL=sum(k*k for k in L)
def pad(a):
    p=(M-N)//2
    b=np.zeros((M,M,M//2+1),dtype=np.complex128)
    b[p:p+N,p:p+N,:N//2+1]=np.fft.fftshift(a,axes=(0,1))
    b=np.fft.ifftshift(b,axes=(0,1));b*=(M/N)**3
    return b
def phys(a): return ir(pad(a),M)
def avg(a): return float(np.mean(a,dtype=np.float64))
def deriv(a,j): return phys(1j*K[j]*a)
j,p=min(states,key=lambda pair:abs(rows[pair[0]]["F"]))
U=np.load(p)
R,_=rhs(U)
h=1e-5
def rate(V):
    Rv,_=rhs(V)
    return inner(V,Rv,q)
directional=(rate(U+h*R)-rate(U-h*R))/(2*h)
W=curl(U); wd=curl(R)
w=[phys(a) for a in W]
# Contract the symmetric strain directly, without storing nine padded components.
Sw=[np.zeros_like(w[0]) for _ in range(3)]
Pdot_g=0.; trace=np.zeros_like(w[0]); diffS=0.
for a in range(3):
    for b in range(a,3):
        A=deriv(U[a],b)
        B=A if a==b else deriv(U[b],a)
        if a==b: trace+=A*A
        else: trace+=2*A*B
        S=(A+B)*.5
        Sw[a]+=S*w[b]
        if a!=b: Sw[b]+=S*w[a]
        del A,B,S
        DS=(deriv(R[a],b)+deriv(R[b],a))*.5
        Pdot_g+=(1 if a==b else 2)*avg(w[a]*DS*w[b]);del DS
        LS=(deriv(-q*U[a],b)+deriv(-q*U[b],a))*.5
        diffS+=(1 if a==b else 2)*avg(w[a]*LS*w[b]);del LS
stretch=sum(avg(v*v) for v in Sw)
lap_dot=0.;lap_sq=0.
for a in range(3):
    Pdot_g+=2*avg(phys(wd[a])*Sw[a])
    lap=phys(-q*W[a]);lap_dot+=avg(lap*Sw[a]);lap_sq+=avg(lap*lap);del lap
del Sw,wd
Qdot_g=2*inner(U,R,q*q)
# Solve pressure Poisson equation on padded mesh; full Hessian contraction.
ph=ft(trace);del trace
qL[0,0,0]=1;ph/=qL;ph[0,0,0]=0;del qL
pressure=0.
for a in range(3):
    for b in range(a,3):
        H=ir(-L[a]*L[b]*ph,M)
        pressure-=(1 if a==b else 2)*avg(w[a]*H*w[b]);del H
del ph,w
# Gradient transport, with all cross terms. Symmetry permits paired contraction.
adv=0.
for a in range(3):
    dw=[deriv(W[a],b) for b in range(3)]
    for b in range(3):
        for c in range(b,3):
            S=(deriv(U[b],c)+deriv(U[c],b))*.5
            adv-=2*(1 if b==c else 2)*avg(dw[b]*S*dw[c]);del S
    del dw
parts=dict(stretch=stretch,pressure=pressure,diffS=nu*diffS,diffW=2*nu*lap_dot,
           minus_nu_Qstretch=2*nu*lap_dot,minus_nu_Qadv=-nu*adv,minus_nu_Qdiff=2*nu*nu*lap_sq)
g=Pdot_g-nu*Qdot_g
diag=dict(t=rows[j]["t"],F=rows[j]["F"],terms=parts,Fdot_continuum_at_sample=sum(parts.values()),
          Fdot_galerkin=g,Fdot_directional=directional,
          directional_relative_error=abs(directional-g)/max(1,abs(g)),
          continuum_relative_defect=abs(sum(parts.values())-g)/max(1,abs(g)))
summary["diagnostics_status"]="completed"
summary["diagnostics"]=diag
(out/"summary.json").write_text(json.dumps(summary,indent=2));print(json.dumps(diag,indent=2),flush=True)
# Native finite check only if the independent diagnostics meet the declared tolerances.
# No PDE claim; do not mark a skipped audit as passed.
import itertools, subprocess, hashlib
from fractions import Fraction
if peak is not None and diag["directional_relative_error"]<=.001 and diag["continuum_relative_defect"]<=.02:
    vals=[Fraction(str(round(v,8))) for v in parts.values()]
    n=len(vals);cases=[]
    for max_count in range(1,n+1):
        clauses=[];expected=False
        for bits in itertools.product((0,1),repeat=n):
            ok=0<sum(bits)<=max_count and sum(v*b for v,b in zip(vals,bits))<0
            expected=expected or ok
            if not ok: clauses.append([-(i+1) if b else i+1 for i,b in enumerate(bits)])
        name=f"negative_subset_at_most_{max_count}"
        cnf=out/(name+".cnf");cert=out/(name+".cert")
        cnf.write_text(f"p cnf {n} {len(clauses)}\n"+"\n".join(" ".join(map(str,c))+" 0" for c in clauses)+"\n")
        raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
        result=json.loads(raw);(out/(name+".json")).write_text(raw)
        assert result["status"]==("SAT" if expected else "UNSAT") and cert.is_file(),result
        cases.append(dict(name=name,status=result["status"],sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    (out/"native-audit.json").write_text(json.dumps(dict(scope="finite rounded subset sign only",cases=cases),indent=2))
else:
    (out/"native-audit.json").write_text(json.dumps(dict(status="NOT_RUN",reason="no resolved crossing or diagnostic tolerances not met")))

