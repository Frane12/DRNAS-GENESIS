"""Pressure-Hessian and joint alignment derivative on pinned periodic fields.
Exact algebra, spectral numerical diagnostics and finite arithmetic only; global UNKNOWN."""
import csv,io,json,zipfile,hashlib,itertools,subprocess,sys,math,shutil,gc
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy import fft
out=Path("pressure-alignment-output");out.mkdir(exist_ok=True)
nu=.08
def verify(path,digest):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
def member(a,name):
    x=[n for n in a.namelist() if n==name or n.endswith("/"+name)]
    assert len(x)==1,x
    return x[0]
verify("reference.zip","bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f")
verify("variance37.zip","1d0bd4e6a6a80c0c60ccf95cd0fbaa87f44b7c172680c7455be73f1f76a09ce8")
with zipfile.ZipFile("variance37.zip") as a:
    old=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(member(a,"checkpoints.csv")).decode()))]
def measure(U,N,ref):
    k=fft.fftfreq(N,1/N);K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
    q=sum(v*v for v in K);safe=np.where(q>0,q,1)
    mask=np.logical_and.reduce(np.broadcast_arrays(*[abs(v)<N/3 for v in K]))
    weight=np.ones(N//2+1);weight[1:-1]=2
    vol=N**3;norm=N**6
    def ir(v):return fft.irfftn(v,s=(N,N,N),axes=(-3,-2,-1),workers=2)
    def ft(v):return fft.rfftn(v,axes=(-3,-2,-1),workers=2)
    def curl(V):return [1j*(K[(i+1)%3]*V[(i+2)%3]-K[(i+2)%3]*V[(i+1)%3]) for i in range(3)]
    def inner(A,B,m=1):return sum(float(np.sum(np.real(np.conj(A[i])*B[i])*m*weight,dtype=np.float64)) for i in range(3))/norm
    Z=inner(U,U,q)/2;Q=inner(U,U,q*q);L=inner(U,U,q**3)
    W=curl(U);w=[ir(x) for x in W];u=[ir(x) for x in U]
    V=np.empty_like(U)
    for i in range(3):
        j,l=(i+1)%3,(i+2)%3;V[i]=ft(u[j]*w[l]-u[l]*w[j])
    d=sum(K[i]*V[i] for i in range(3))/safe
    for i in range(3):V[i]=(V[i]-K[i]*d)*mask-nu*q*U[i]
    del d,mask
    rate=inner(U,V,q)
    pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
    def sh(i,j,V):return .5j*(K[j]*V[i]+K[i]*V[j])
    S=[ir(sh(i,j,U)).reshape(-1) for i,j in pairs]
    M=[[ir(1j*K[j]*W[i]).reshape(-1) for j in range(3)] for i in range(3)]
    del W
    # Pressure Poisson: Delta p=-tr((grad u)^2). Retain full quadratic source.
    tr=np.zeros(vol)
    for (i,j),s in zip(pairs,S):tr+=(1 if i==j else 2)*s*s
    for wi in w:tr-=.5*wi.reshape(-1)**2
    ph=ft(tr.reshape((N,)*3))/safe;ph[0,0,0]=0
    del tr,safe
    J=C2=I=JSsq=JOmega=0.
    for start in range(0,vol,32768):
        end=min(start+32768,vol);sl=slice(start,end);n=end-start
        s=np.empty((n,3,3));m=np.empty((n,3,3))
        for (i,j),val in zip(pairs,S):s[:,i,j]=val[sl];s[:,j,i]=val[sl]
        for i,j in itertools.product(range(3),repeat=2):m[:,i,j]=M[i][j][sl]
        mt=m.transpose(0,2,1);c=m@mt-mt@m
        ww=np.stack([wi.reshape(-1)[sl] for wi in w],axis=1)
        J+=np.sum(s*c)/vol;C2+=np.sum(c*c)/vol
        I+=np.sum(np.sum(m*m,axis=(1,2))**2)/vol
        JSsq-=np.sum((s@s)*c)/vol
        # Omega^2=(omega outer omega-|omega|^2 Id)/4; trace(C)=0.
        JOmega-=np.einsum("ni,nij,nj->",ww,c,ww,optimize=True)/(4*vol)
    JSE=JSadv=Jpressure=Jvisc=0.
    for i,j in pairs:
        factor=1 if i==j else 2
        cij=np.zeros(vol)
        for k0 in range(3):
            cij+=M[i][k0]*M[j][k0]-M[k0][i]*M[k0][j]
        spec=sh(i,j,U)
        JSE+=factor*np.sum(cij*ir(sh(i,j,V)).reshape(-1))/vol
        Jpressure+=factor*np.sum(cij*ir(K[i]*K[j]*ph).reshape(-1))/vol
        Jvisc+=factor*nu*np.sum(cij*ir(-q*spec).reshape(-1))/vol
        for k0 in range(3):
            JSadv+=factor*np.sum(cij*u[k0].reshape(-1)*ir(1j*K[k0]*spec).reshape(-1))/vol
        del cij,spec
    JSM=JSE+JSadv
    Sbudget=JSsq+JOmega+Jpressure+Jvisc
    Sdef=abs(JSM-Sbudget)/max(1,abs(JSM),abs(Sbudget))
    assert Sdef<1e-7,(N,Sdef,JSM,Sbudget)
    del u,w,ph;gc.collect()
    Wt=curl(V);del V
    Mt=[[ir(1j*K[j]*Wt[i]).reshape(-1) for j in range(3)] for i in range(3)]
    del Wt
    JCE=C2dot=Idot=0.
    for start in range(0,vol,32768):
        end=min(start+32768,vol);sl=slice(start,end);n=end-start
        s=np.empty((n,3,3));m=np.empty((n,3,3));d=np.empty((n,3,3))
        for (i,j),val in zip(pairs,S):s[:,i,j]=val[sl];s[:,j,i]=val[sl]
        for i,j in itertools.product(range(3),repeat=2):
            m[:,i,j]=M[i][j][sl];d[:,i,j]=Mt[i][j][sl]
        mt=m.transpose(0,2,1);dt=d.transpose(0,2,1);c=m@mt-mt@m
        cd=d@mt+m@dt-dt@m-mt@d
        JCE+=np.sum(s*cd)/vol
        C2dot+=2*np.sum(c*cd)/vol
        Idot+=4*np.sum(np.sum(m*m,axis=(1,2))*np.sum(m*d,axis=(1,2)))/vol
    del S,M,Mt
    Jdot=JSE+JCE
    JCM=JCE-JSadv # global advection cancellation: material C contribution is inferred by subtraction.
    assert abs(Jdot-(Sbudget+JCM))/max(1,abs(Jdot))<1e-7
    assert min(J,Z,C2,I)>0
    for key,v in (("J",J),("Z",Z),("commutator_L2_squared",C2),("M_L4_fourth",I)):
        assert abs(v-ref[key])/max(1,abs(ref[key]))<1e-8,(key,v,ref[key])
    alpha=J/math.sqrt(Z*C2);beta=math.sqrt(C2/(2*I));Y=J**4/(4*Z*I**2)
    alog=Jdot/J-rate/(2*Z)-C2dot/(2*C2)
    blog=C2dot/(2*C2)-Idot/(2*I)
    ylog=4*Jdot/J-rate/Z-2*Idot/I
    assert abs(ylog-(4*(alog+blog)+rate/Z))<1e-9
    RQ=J/(nu*L)
    r=dict(t=ref["t"],N=N,Z=Z,Zdot=rate,Q=Q,L=L,J=J,Jdot=Jdot,I=I,Idot=Idot,C2=C2,C2dot=C2dot,
        alpha=alpha,beta=beta,Y=Y,alpha_log_rate=alog,beta_log_rate=blog,Y_log_rate=ylog,RQ=RQ,
        Jdot_pressure=Jpressure,Jdot_S_squared=JSsq,Jdot_rotation_squared=JOmega,Jdot_S_viscosity=Jvisc,
        Jdot_material_C_remainder=JCM,Jdot_Eulerian_S=JSE,Jdot_Eulerian_C=JCE,Jdot_advective_S=JSadv,
        Ylog_pressure=4*Jpressure/J,Ylog_S_squared=4*JSsq/J,Ylog_rotation_squared=4*JOmega/J,
        Ylog_S_viscosity=4*Jvisc/J,Ylog_material_C_remainder=4*JCM/J,
        Ylog_enstrophy=-rate/Z,Ylog_fourth_moment=-2*Idot/I,S_material_relative_defect=Sdef)
    return r
results=[]
with zipfile.ZipFile("reference.zip") as a:
    for step in (758,759,760):
        target=Path("checkpoint.npy")
        with a.open(member(a,f"mechanism256-output/state_{step:04d}.npy")) as src,target.open("wb") as dst:shutil.copyfileobj(src,dst)
        U0=np.load(target,mmap_mode="r");assert U0.shape==(3,256,256,129)
        for N in ((128,256) if step==759 else (256,)):
            if N==256:U=U0
            else:
                ids=np.r_[0:N//2,256-N//2:256]
                U=np.array(U0[:,ids,:,:][:,:,ids,:][:,:,:,:N//2+1],copy=True)*(N/256)**3
                k=fft.fftfreq(N,1/N);K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
                U*=np.logical_and.reduce(np.broadcast_arrays(*[abs(v)<N/3 for v in K]))
            ref=next(r for r in old if r["N"]==N and abs(r["t"]-step*.001)<1e-12)
            r=measure(U,N,ref);results.append(r)
            print("PRESSURE_ALIGNMENT",json.dumps(r),flush=True)
            del U;gc.collect()
        del U0;target.unlink()
with (out/"checkpoints.csv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
g=[r for r in results if r["N"]==256];a,c=g[0],g[-1];b=g[1];dt=c["t"]-a["t"]
sec=math.log(c["Y"]/a["Y"])/dt
derivative_comparison=dict(Y_log_secant=sec,Y_log_center=b["Y_log_rate"],
    relative_secant_defect=abs(sec-b["Y_log_rate"])/max(1,abs(sec)),
    Jdot_secant=(c["J"]-a["J"])/dt,Jdot_center=b["Jdot"],
    Idot_secant=(c["I"]-a["I"])/dt,Idot_center=b["Idot"])
print("DERIVATIVE_COMPARISON",json.dumps(derivative_comparison),flush=True)

# Exact local tensor/ratio controls. Arbitrary matrices are NOT full NS trajectories.
domain=list(itertools.product(range(1,5),repeat=4))
def dot(A,B):return sum(A[i][j]*B[i][j] for i,j in itertools.product(range(3),repeat=2))
def mm(A,B):return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def tr(A):return [list(x) for x in zip(*A)]
def sub(A,B):return [[A[i][j]-B[i][j] for j in range(3)] for i in range(3)]
def v(a,b,c,d):
    M=[[F(a),F(b),F(0)],[F(c-2),-F(a),F(d)],[F(0),F(0),F(0)]]
    Mt=tr(M);C=sub(mm(M,Mt),mm(Mt,M))
    iso=[[F(d) if i==j else F(0) for j in range(3)] for i in range(3)]
    H=[[F(c-2),F(b-2),F(0)],[F(b-2),F(d-2),F(0)],[F(0),F(0),F(4-c-d)]]
    jp=-dot(H,C)
    jl=F(a,4);zl=F(b-2,4);il=F(c,4);cl=F(d,4)
    al=jl-zl/2-cl/2;bl=cl/2-il/2;yl=4*jl-zl-2*il
    return dot(iso,C),jp,yl,4*(al+bl)+zl,jl,zl,il
for x in domain:
    i,p,y,z,j,l,m=v(*x)
    assert i==0 and y==z
queries=[
 ("isotropic_pressure_contributes",lambda *x:v(*x)[0]!=0,"UNSAT"),
 ("deviatoric_pressure_can_increase_J",lambda *x:v(*x)[1]>0,"SAT"),
 ("deviatoric_pressure_can_decrease_J",lambda *x:v(*x)[1]<0,"SAT"),
 ("joint_log_identity_failure",lambda *x:v(*x)[2]!=v(*x)[3],"UNSAT"),
 ("fourth_moment_growth_alone_prevents_Y_growth",lambda *x:v(*x)[6]>0 and v(*x)[2]>0,"SAT"),
 ("joint_depletion_gate_failure",lambda *x:4*v(*x)[4]<=v(*x)[5]+2*v(*x)[6] and v(*x)[2]>0,"UNSAT"),
 ("Y_decreases_despite_J_growth",lambda *x:v(*x)[4]>0 and v(*x)[2]<0,"SAT"),
 ("fixed_energy_scale_invariance_of_joint_Y",lambda a,b,c,d:F(a**52,a**4*a**44)!=a**4,"UNSAT")]
# Compression lambda=n^2: J~n^13, Z~n^4, I~n^22, so Y~n^4.
for n in range(1,129):assert F(n**52,n**4*n**44)==n**4
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected,(name,len(allowed))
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
(out/"summary.json").write_text(json.dumps(dict(scope="periodic instantaneous diagnostics, local matrix and scalar controls, conditional R3 criterion only, global UNKNOWN",
    snapshots=results,derivative_comparison=derivative_comparison,native=native),indent=2))
print("PRESSURE_ALIGNMENT38_VERIFIED",len(native),flush=True)
