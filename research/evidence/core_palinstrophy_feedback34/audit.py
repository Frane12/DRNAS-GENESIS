"""Palinstrophy production/gradient compression audit on pinned periodic fields.
Exact integral identities for smooth fields, discrete numerical checks and finite scalar controls.
No continuum time bounds or global regularity claim."""
import csv, io, json, zipfile, hashlib, itertools, subprocess, sys, math, shutil, gc
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy import fft
out=Path("palinstrophy-feedback-output");out.mkdir(exist_ok=True)
nu=.08
digest="bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f"
with open("reference.zip","rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
def member(a,name):
    x=[n for n in a.namelist() if n==name or n.endswith("/"+name)]
    assert len(x)==1,x
    return x[0]
def write(name,data):
    if data:
        with (out/name).open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def measure(U,N,ref):
    k=fft.fftfreq(N,1/N);K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
    q=sum(v*v for v in K);safe=np.where(q>0,q,1)
    mask=np.logical_and.reduce(np.broadcast_arrays(*[abs(v)<N/3 for v in K]))
    weight=np.ones(N//2+1);weight[1:-1]=2
    norm=N**6;vol=N**3
    def ir(v):return fft.irfftn(v,s=(N,N,N),axes=(-3,-2,-1),workers=2)
    def ft(v):return fft.rfftn(v,axes=(-3,-2,-1),workers=2)
    def curl(V):return [1j*(K[(i+1)%3]*V[(i+2)%3]-K[(i+2)%3]*V[(i+1)%3]) for i in range(3)]
    def inner(A,B,m=1):return sum(float(np.sum(np.real(np.conj(A[i])*B[i])*m*weight,dtype=np.float64)) for i in range(3))/norm
    E=inner(U,U)/2;Z=inner(U,U,q)/2;Q=inner(U,U,q*q)
    tail=inner(U,U,q*q*(q>=(N/4)**2))/Q
    W=curl(U);w=[ir(x) for x in W];u=[ir(x) for x in U]
    V=np.empty_like(U)
    for i in range(3):
        j,l=(i+1)%3,(i+2)%3;V[i]=ft(u[j]*w[l]-u[l]*w[j])
    del u
    d=sum(K[i]*V[i] for i in range(3))/safe
    for i in range(3):V[i]=(V[i]-K[i]*d)*mask-nu*q*U[i]
    del d,safe,mask
    rate=inner(U,V,q);Qdot=2*inner(U,V,q*q)
    visc=-2*nu*inner(U,U,q*q*q)
    wd=curl(V);wt=[ir(x).reshape(-1) for x in wd];del wd
    w=[x.reshape(-1) for x in w]
    pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
    S=[];pdS=0.
    for i,j in pairs:
        s=ir(.5j*(K[j]*U[i]+K[i]*U[j]));S.append(s.reshape(-1))
        st=ir(.5j*(K[j]*V[i]+K[i]*V[j])).reshape(-1)
        pdS+=(1 if i==j else 2)*float(np.sum(w[i]*w[j]*st))/vol
        del st,s
    del V
    lap=[ir(-q*x).reshape(-1) for x in W]
    D=[[ir(1j*K[j]*W[i]).reshape(-1) for j in range(3)] for i in range(3)]
    del W
    P=pdw=A=A1=B=Bneg=Bpos=0.
    Baxis=np.zeros(3);gradient_norm=0.
    for start in range(0,vol,32768):
        end=min(start+32768,vol);sl=slice(start,end);n=end-start
        s=np.empty((n,3,3));grad=np.empty((n,3,3))
        for (i,j),val in zip(pairs,S):s[:,i,j]=val[sl];s[:,j,i]=val[sl]
        for i in range(3):
            for j in range(3):grad[:,i,j]=D[i][j][sl]
        wv=np.stack([x[sl] for x in w],axis=1)
        wtv=np.stack([x[sl] for x in wt],axis=1)
        lv=np.stack([x[sl] for x in lap],axis=1)
        sw=np.einsum("nij,nj->ni",s,wv)
        P+=np.sum(wv*sw)/vol;pdw+=2*np.sum(wtv*sw)/vol
        A-=2*np.sum(lv*sw)/vol
        A1+=2*np.einsum("nik,nij,njk->",grad,s,grad,optimize=True)/vol
        B-=2*np.einsum("nik,nkl,nil->",grad,s,grad,optimize=True)/vol
        gradient_norm+=np.sum(grad*grad)/vol
        lam,Vectors=np.linalg.eigh(s)
        axes=np.matmul(grad,Vectors)
        parts=-2*lam*np.sum(axes*axes,axis=1)/vol
        Baxis+=np.sum(parts,axis=0)
        Bneg+=float(np.sum(np.where(lam<0,parts,0)))
        Bpos+=float(np.sum(np.where(lam>0,parts,0)))
    del S,D,w,wt,lap
    Pdot=pdS+pdw;A2=A-A1
    R=P/(nu*Q);Fd=Pdot-nu*Qdot
    aa=Pdot/P;bb=Qdot/Q
    H=max(rate,0)/Z**2
    threshold=R*aa-2*(R-1)*rate/Z
    Hdot_raw=Fd/Z**2-2*rate**2/Z**3
    Hdot_ratio=nu*Q/Z**2*(threshold-bb)
    rel=abs(A+B+visc-Qdot)/max(1,abs(Qdot))
    r=dict(t=ref["t"],N=N,E=E,Z=Z,Q=Q,P=P,F=rate,R=R,H=H,
        Qdot=Qdot,Qdot_stretch=A,Qdot_stretch_gradient_alignment=A1,
        Qdot_stretch_strain_gradient=A2,Qdot_transport_gradient=B,
        transport_compressive=Bneg,transport_extensional=Bpos,
        transport_axis_min=float(Baxis[0]),transport_axis_mid=float(Baxis[1]),transport_axis_max=float(Baxis[2]),
        Qdot_viscosity=visc,Qdot_identity_relative_defect=rel,
        transport_eigen_relative_defect=abs(B-float(sum(Baxis)))/max(1,abs(B)),
        gradient_norm_relative_defect=abs(gradient_norm-Q)/Q,
        Pdot=Pdot,Pdot_vorticity=pdw,Pdot_strain=pdS,Fdot=Fd,
        relative_P_rate=aa,relative_Q_rate=bb,ratio_derivative=R*(aa-bb),
        Q_rate_threshold_for_H_decrease=threshold,normalized_excess_raw_derivative=Hdot_raw,
        normalized_excess_derivative=Hdot_raw if rate>0 else 0.,
        H_derivative_identity_error=abs(Hdot_raw-Hdot_ratio),
        viscous_requirement=nu*Q/(2*Z),
        viscous_requirement_derivative=nu*Qdot/(2*Z)-nu*Q*rate/(2*Z**2),
        tailQ=tail,trace_F_defect=abs(rate-ref["F"]),trace_P_relative_defect=abs(P-ref["P"])/max(1,abs(ref["P"])),
        trace_Q_relative_defect=abs(Q-ref["Q"])/Q)
    assert rel<1e-8,r
    assert r["transport_eigen_relative_defect"]<1e-8 and r["gradient_norm_relative_defect"]<1e-10
    assert r["H_derivative_identity_error"]<1e-9 and Bneg>=0 and Bpos<=0
    if N==256:
        assert r["trace_P_relative_defect"]<1e-9 and r["trace_Q_relative_defect"]<1e-9
    return r
with zipfile.ZipFile("reference.zip") as a:
    base="mechanism256-output/"
    trace=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(member(a,base+"trace.csv")).decode()))]
    reference_summary=json.loads(a.read(member(a,base+"summary.json")))
    assert len(trace)==851 and reference_summary["N"]==256
    result=[]
    for step in (758,759,760):
        ref=trace[step];assert abs(ref["t"]-step*.001)<1e-12
        target=Path("checkpoint.npy")
        with a.open(member(a,base+f"state_{step:04d}.npy")) as src,target.open("wb") as dst:shutil.copyfileobj(src,dst)
        U0=np.load(target,mmap_mode="r");assert U0.shape==(3,256,256,129)
        for N in (128,256):
            if N==256:U=U0
            else:
                ids=np.r_[0:N//2,256-N//2:256]
                U=np.array(U0[:,ids,:,:][:,:,ids,:][:,:,:,:N//2+1],copy=True)*(N/256)**3
                k=fft.fftfreq(N,1/N);K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
                U*=np.logical_and.reduce(np.broadcast_arrays(*[abs(v)<N/3 for v in K]))
            r=measure(U,N,ref);result.append(r)
            print("PALINSTROPHY",json.dumps(r),flush=True)
            del U;gc.collect()
        del U0;target.unlink()
write("checkpoints.csv",result)
center=next(r for r in result if r["N"]==256 and abs(r["t"]-.759)<1e-10)
a=reference_summary["diagnostics"]
assert abs(a["t"]-center["t"])<1e-10
old=a["terms"]
independent=dict(
    Qdot_stretch=-old["minus_nu_Qstretch"]/nu,
    Qdot_transport_gradient=-old["minus_nu_Qadv"]/nu,
    Qdot_viscosity=-old["minus_nu_Qdiff"]/nu,
    Fdot=a["Fdot_galerkin"])
for k,v in independent.items():assert abs(center[k]-v)/max(1,abs(v))<1e-8,(k,center[k],v)
# Full trace: secant derivatives are diagnostics, not continuous sign certificates.
edges=[]
for a,b in zip(trace,trace[1:]):
    dt=b["t"]-a["t"];P=(a["P"]+b["P"])/2;Q=(a["Q"]+b["Q"])/2;Z=(a["Z"]+b["Z"])/2
    rate=P-nu*Q;R=P/(nu*Q);pd=(b["P"]-a["P"])/dt;qd=(b["Q"]-a["Q"])/dt
    aa=pd/P if P>0 else None;bb=qd/Q
    crit=R*aa-2*(R-1)*rate/Z if aa is not None else None
    h0=max(a["F"],0)/a["Z"]**2;h1=max(b["F"],0)/b["Z"]**2
    edges.append(dict(t0=a["t"],t1=b["t"],Qdot_secant=qd,Pdot_secant=pd,F=rate,R=R,
        relative_P_rate=aa,relative_Q_rate=bb,critical_Q_rate=crit,
        H0=h0,H1=h1,H_change=h1-h0,H_decrease_gate=(bb>=crit) if crit is not None else None,
        positive_excess_increment=max(h1-h0,0)))
active=[r for r in edges if r["F"]>0]
diag=dict(samples=len(trace),active_intervals=len(active),
    positive_Qdot_active=sum(r["Qdot_secant"]>0 for r in active),
    positive_Qdot_and_increasing_H=sum(r["Qdot_secant"]>0 and r["H_change"]>0 for r in active),
    gate_met_active=sum(r["H_decrease_gate"] for r in active),
    positive_H_variation=sum(r["positive_excess_increment"] for r in edges),
    max_Qdot_secant=max(r["Qdot_secant"] for r in edges),
    archived_independent_comparison={k:abs(center[k]-v)/max(1,abs(v)) for k,v in independent.items()})
print("PALINSTROPHY_TRACE",json.dumps(diag),flush=True);write("trace-edges.csv",edges)
# Exact scalar obstruction, not an actual NS solution:
# alpha=k/(k+1), Z=(1-t)^(-alpha), F=Z', nu=1, Q=F, P=2F.
# At t=1-n^(-k-1): finite energy clock; Qdot>0, H grows, R=2 constant.
# Standard energy Cauchy and interpolation P^4<=32 Z^3 Q^3 hold for k>=2.
domain=list(itertools.product(range(1,17),range(2,18)))
def v(n,k):
    a=F(k,k+1);Z=F(n**k);q=a*n**(2*k+1);p=2*q
    qd=a*(a+1)*n**(3*k+2);pd=2*qd;H=q/Z**2
    E=4+F(2*(k+1),n);clock=F(k+1)*(1-F(1,n))
    hdot=qd/Z**2-2*q*q/Z**3
    R=F(2);ar=pd/p;br=qd/q;crit=R*ar-2*(R-1)*q/Z
    return Z,q,p,qd,pd,H,E,clock,hdot,br,crit
for n,k in domain:
    Z,q,p,qd,pd,H,E,clock,hdot,br,crit=v(n,k)
    assert qd>0 and hdot>0 and q>=2*Z**2/E and p**4<=32*Z**3*q**3 and clock<k+1
    assert hdot==q/Z**2*(crit-br)
queries=[
 ("scalar_positive_Qdot_with_positive_Hdot",lambda n,k:v(n,k)[3]>0 and v(n,k)[8]>0,"SAT"),
 ("H_decrease_gate_failure",lambda n,k:v(n,k)[9]>=v(n,k)[10] and v(n,k)[8]>0,"UNSAT"),
 ("H_derivative_rate_identity_failure",lambda n,k:v(n,k)[8]!=v(n,k)[1]/v(n,k)[0]**2*(v(n,k)[10]-v(n,k)[9]),"UNSAT"),
 ("scalar_interpolation_failure",lambda n,k:v(n,k)[2]**4>32*v(n,k)[0]**3*v(n,k)[1]**3,"UNSAT"),
 ("finite_energy_clock_with_large_excess",lambda n,k:v(n,k)[7]<k+1 and v(n,k)[5]>8,"SAT"),
 ("scalar_energy_cauchy_failure",lambda n,k:v(n,k)[1]<2*v(n,k)[0]**2/v(n,k)[6],"UNSAT"),
 ("positive_Qdot_does_not_imply_ratio_decline",lambda n,k:v(n,k)[3]>0 and v(n,k)[4]/v(n,k)[2]==v(n,k)[3]/v(n,k)[1],"SAT"),
 ("critical_rate_not_automatically_reached",lambda n,k:v(n,k)[9]<v(n,k)[10],"SAT")]
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    cnf=out/(name+".cnf");cert=out/(name+".cert")
    cnf.write_text(f"p cnf 8 {len(clauses)}\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);r=json.loads(raw)
    assert r["status"]==expected and cert.is_file()
    native.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
        allowed=len(allowed),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),
        cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print("NATIVE",json.dumps(native[-1]),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="periodic snapshots and finite scalar controls; conditional criterion only; global UNKNOWN",
    snapshots=result,trace_diagnostics=diag,native=native),indent=2))
print("PALINSTROPHY_FEEDBACK34_VERIFIED",len(native),flush=True)
