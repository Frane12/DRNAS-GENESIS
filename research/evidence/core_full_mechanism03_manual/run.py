"""Reference periodic PDE diagnostics, not a proof of R3 regularity."""
import os, sys, json, csv, itertools, subprocess, hashlib
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy import fft
N=int(sys.argv[1]); dt=float(sys.argv[2]); nu=float(sys.argv[3])
out=Path("mechanism-output");out.mkdir(exist_ok=True)
axes=(-3,-2,-1)
def fftn(a): return fft.fftn(a,axes=axes,workers=2)
def ifftn(a): return fft.ifftn(a,axes=axes,workers=2).real
def grid(n):
    k=fft.fftfreq(n,1/n)
    K=np.array(np.meshgrid(k,k,k,indexing="ij"))
    q=np.sum(K*K,axis=0)
    return K,q,np.where(q>0,q,1)
K,q,safe=grid(N)
mask=np.max(abs(K),axis=0)<N/3
def project(U,K,safe):
    return U-K*np.sum(K*U,axis=0)/safe
def curl(U,K): return 1j*np.cross(K,U,axisa=0,axisb=0,axisc=0)
def rhs(U):
    u=ifftn(U); w=ifftn(curl(U,K))
    nl=fftn(np.cross(u,w,axisa=0,axisb=0,axisc=0))
    return project(nl,K,safe)*mask-nu*q*U
def moments(U,R):
    U2=np.sum(abs(U)**2,axis=0)/N**6
    E=.5*np.sum(U2); Z=.5*np.sum(q*U2); Q=np.sum(q*q*U2)
    F=np.real(np.sum(q*np.conj(U)*R))/N**6
    return dict(E=float(E),Z=float(Z),Q=float(Q),P=float(F+nu*Q),F=float(F))
x=2*np.pi*np.arange(N)/N
X,Y,Z0=np.meshgrid(x,x,x,indexing="ij")
U=project(fftn(-np.array([1.2*np.sin(Z0),4*np.sin(X),4*np.sin(Y)+4*np.sin(X+Y)])),K,safe)*mask
rows=[]; states=[]; cross=None; prev=None
steps=round(.85/dt)
for j in range(steps+1):
    r=rhs(U); m=moments(U,r); m["t"]=j*dt; rows.append(m)
    if cross is None and j and rows[-2]["F"]>0>=m["F"]:
        cross=j; states=[(j-1,prev.copy()),(j,U.copy())]
    elif cross is not None and j==cross+1: states.append((j,U.copy()))
    if j%40==0: print("step",j,"F",m["F"],flush=True)
    if j==steps: break
    if cross is None: prev=U.copy()
    k2=rhs(U+dt*r/2); k3=rhs(U+dt*k2/2); k4=rhs(U+dt*k3)
    U=project(U+dt*(r+2*k2+2*k3+k4)/6,K,safe)*mask
with (out/"trace.csv").open("w") as f:
    wr=csv.DictWriter(f,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
if not states: states=[(steps,U.copy())]
# Use a 3/2 grid for independent quartic spatial integrals and quadratic pressure.
M=3*N//2
L,qL,safeL=grid(M)
def pad(U):
    v=np.fft.fftshift(U,axes=axes)
    p=(M-N)//2
    v=np.pad(v,[(0,0)]*(v.ndim-3)+[(p,p)]*3)
    return np.fft.ifftshift(v,axes=axes)*(M/N)**3
def grad(U): return np.stack([ifftn(1j*L[j]*U) for j in range(3)],axis=1)
def sym(A): return (A+A.swapaxes(0,1))/2
def mean_dot(a,b): return float(np.mean(np.sum(a*b,axis=0)))
def mul(A,w): return np.einsum("ij...,j...->i...",A,w,optimize=True)
def diagnose(j,U):
    R=rhs(U); Up=pad(U); Rp=pad(R)
    w=ifftn(curl(Up,L)); wd=ifftn(curl(Rp,L))
    A=grad(Up); S=sym(A); Sd=sym(grad(Rp))
    Sw=mul(S,w)
    # Full pressure, including frequencies above the Galerkin cutoff.
    tr=np.einsum("ij...,ji...->...",A,A,optimize=True)
    ph=fftn(tr)/safeL; ph[0,0,0]=0
    H=np.array([[ifftn(-L[a]*L[b]*ph) for b in range(3)] for a in range(3)])
    lapw=ifftn(-qL*curl(Up,L)); lapS=sym(grad(-qL*Up))
    dw=grad(curl(Up,L))
    p_stretch=mean_dot(Sw,Sw)
    p_pressure=-mean_dot(w,mul(H,w))
    p_diffS=nu*mean_dot(w,mul(lapS,w))
    p_diffW=2*nu*mean_dot(lapw,Sw)
    q_stretch=-2*mean_dot(lapw,Sw)
    q_adv=-2*float(np.mean(np.einsum("ik...,jk...,ij...->...",dw,A,dw,optimize=True)))
    q_diff=-2*nu*mean_dot(lapw,lapw)
    Pdot_g=2*mean_dot(wd,Sw)+mean_dot(w,mul(Sd,w))
    Qdot_g=-2*mean_dot(lapw,wd)
    parts=dict(stretch=p_stretch,pressure=p_pressure,diffS=p_diffS,diffW=p_diffW,
               minus_nu_Qstretch=-nu*q_stretch,minus_nu_Qadv=-nu*q_adv,minus_nu_Qdiff=-nu*q_diff)
    continuum=sum(parts.values()); galerkin=Pdot_g-nu*Qdot_g
    # Independent central directional finite difference of F along the actual Galerkin RHS.
    h=1e-5
    def F(V): return moments(V,rhs(V))["F"]
    directional=(F(U+h*R)-F(U-h*R))/(2*h)
    finite_time=(rows[min(j+1,steps)]["F"]-rows[max(j-1,0)]["F"])/(dt*(min(j+1,steps)-max(j-1,0)))
    z=rows[j]["Z"]; Q=rows[j]["Q"]; P=rows[j]["P"]
    # Energy weighted global moments; not local core geometry.
    return dict(t=j*dt,F=rows[j]["F"],Z=z,Q=Q,P=P,sigma=P/(2*z),ell2=2*z/Q,
       terms=parts,Pdot_g=Pdot_g,Qdot_g=Qdot_g,Fdot_continuum_at_sample=continuum,
       Fdot_galerkin=galerkin,Fdot_directional=directional,Fdot_time_difference=finite_time,
       projection_and_numerical_defect=galerkin-continuum,
       directional_relative_error=abs(directional-galerkin)/max(1,abs(galerkin)),
       continuum_relative_defect=abs(continuum-galerkin)/max(1,abs(galerkin)))
diags=[diagnose(j,V) for j,V in states]
peak=None if cross is None else rows[cross-1]["t"]+dt*rows[cross-1]["F"]/(rows[cross-1]["F"]-rows[cross]["F"])
energy_res=max(abs((b["E"]-a["E"])/dt+nu*(a["Z"]+b["Z"])) for a,b in zip(rows,rows[1:]))
summary=dict(N=N,dt=dt,nu=nu,first_peak=peak,energy_residual=energy_res,diagnostics=diags,
   scope="periodic reference spectral calculation; continuum R3 UNKNOWN",
   not_run=["moving core geometry and circulation","local fluxes","near/far pressure split","multiple families and viscosity sweep","tangent viscosity PDE"])
(out/"summary.json").write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2),flush=True)
# Native CORE finite sign/subset check of rounded additive terms, only if diagnostics agree.
# This is a finite arithmetic query, NOT a causal PDE intervention or proof of signs in R3.
if cross is not None:
    d=min(diags,key=lambda d:abs(d["F"]))
    if d["continuum_relative_defect"]<=.02 and d["directional_relative_error"]<=.001:
        values=[Fraction(str(round(v,8))) for v in d["terms"].values()]
        n=len(values)
        cases=[]
        for max_count in range(1,n+1):
            # Existential: can a subset of at most max_count signed terms sum to a negative number?
            clauses=[]
            for bits in itertools.product((0,1),repeat=n):
                if not (0<sum(bits)<=max_count and sum(v*b for v,b in zip(values,bits))<0):
                    clauses.append([-(i+1) if b else i+1 for i,b in enumerate(bits)])
            name=f"negative_subset_at_most_{max_count}"
            cnf=out/(name+".cnf"); cert=out/(name+".cert")
            cnf.write_text(f"p cnf {n} {len(clauses)}\n"+"\n".join(" ".join(map(str,c))+" 0" for c in clauses)+"\n")
            raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
            result=json.loads(raw); (out/(name+".json")).write_text(raw)
            assert result["status"] in ("SAT","UNSAT") and cert.is_file(),result
            expected=any(0<sum(bits)<=max_count and sum(v*b for v,b in zip(values,bits))<0 for bits in itertools.product((0,1),repeat=n))
            assert result["status"]==("SAT" if expected else "UNSAT"),result
            cases.append(dict(name=name,status=result["status"],sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
        (out/"native-audit.json").write_text(json.dumps(dict(scope="finite rounded subset sign only, not causality",cases=cases),indent=2))
    else: (out/"native-audit.json").write_text(json.dumps(dict(status="NOT_RUN",reason="diagnostic defect exceeds tolerance")))
else: (out/"native-audit.json").write_text(json.dumps(dict(status="NOT_RUN",reason="no positive-to-negative crossing")))
