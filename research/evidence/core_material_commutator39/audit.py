"""Material gradient commutator ledger; pinned periodic fields, finite algebra only.
M_ij=partial_j omega_i, A_ij=partial_j u_i, Dt M=[A,M]+(omega.grad)A+nu Delta M.
"""
import csv,io,json,zipfile,hashlib,itertools,subprocess,sys,math,shutil,gc
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy import fft
out=Path("material-commutator-output");out.mkdir(exist_ok=True)
nu=.08
def verify(path,digest):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
def member(a,name):
    x=[n for n in a.namelist() if n==name or n.endswith("/"+name)]
    assert len(x)==1,x
    return x[0]
verify("reference.zip","bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f")
verify("alignment38.zip","335219614f27348fa9c7af742e42c86e0ca7b889604c2d503bfb5e1151ec1b92")
with zipfile.ZipFile("alignment38.zip") as a:
    old=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(member(a,"checkpoints.csv")).decode()))]
def measure(U,N,ref):
    k=fft.fftfreq(N,1/N);K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
    q=sum(v*v for v in K);vol=N**3
    def ir(v):return fft.irfftn(v,s=(N,N,N),axes=(-3,-2,-1),workers=2)
    W=[1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)]
    w=[ir(x).reshape(-1) for x in W]
    pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
    S=[ir(.5j*(K[j]*U[i]+K[i]*U[j])).reshape(-1) for i,j in pairs]
    M=[[ir(1j*K[j]*W[i]).reshape(-1) for j in range(3)] for i in range(3)]
    # Memory-mapped test gradients avoid holding all derivative tensors at once.
    G=np.lib.format.open_memmap("test_gradient.npy",mode="w+",dtype=np.float64,shape=(3,3,vol))
    m2=np.zeros(vol)
    J=I=Q=Js=Jo=Is=Io=Knorm=0.
    for start in range(0,vol,32768):
        end=min(start+32768,vol);sl=slice(start,end);n=end-start
        s=np.empty((n,3,3));m=np.empty((n,3,3));o=np.zeros((n,3,3))
        for (i,j),v in zip(pairs,S):s[:,i,j]=v[sl];s[:,j,i]=v[sl]
        for i,j in itertools.product(range(3),repeat=2):m[:,i,j]=M[i][j][sl]
        for i in range(3):
            j,l=(i+1)%3,(i+2)%3;o[:,j,l]=-.5*w[i][sl];o[:,l,j]=.5*w[i][sl]
        g=s@m-m@s;rot=o@m-m@o
        m2[sl]=np.sum(m*m,axis=(1,2))
        j=np.sum(m*g,axis=(1,2))
        J+=float(np.sum(j))/vol;Q+=float(np.sum(m2[sl]))/vol;I+=float(np.sum(m2[sl]**2))/vol
        Knorm+=float(np.sum(g*g))/vol
        Js+=2*float(np.sum(g*g))/vol
        Jo+=2*float(np.sum(g*rot))/vol
        Is+=4*float(np.sum(m2[sl]*j))/vol
        Io+=4*float(np.sum(m2[sl]*np.sum(m*rot,axis=(1,2))))/vol
        G[:,:,sl]=g.transpose(1,2,0)
    del S
    G.flush();gc.collect()
    Jb=Jd=Ib=Id=diff_grad=diff_rad=0.
    # B_ij=(omega.grad)A_ij; use commutation of derivatives, no model of strain geometry.
    for i,j in itertools.product(range(3),repeat=2):
        b=np.zeros(vol)
        for l in range(3):
            x=ir(-K[j]*K[l]*U[i]).reshape(-1)
            b+=w[l]*x;del x
        Jb+=2*float(np.dot(G[i,j],b))/vol
        Ib+=4*float(np.dot(m2*M[i][j],b))/vol
        del b
        d=ir(-nu*q*1j*K[j]*W[i]).reshape(-1)
        Jd+=2*float(np.dot(G[i,j],d))/vol
        Id+=4*float(np.dot(m2*M[i][j],d))/vol
        del d
    # Independent integration-by-parts identity for viscous I derivative:
    # I'_nu=-4nu int |M|²|grad M|² -8nu int sum_l(M:partial_l M)².
    for l in range(3):
        radial=np.zeros(vol)
        for i,j in itertools.product(range(3),repeat=2):
            dm=ir(-K[l]*K[j]*W[i]).reshape(-1)
            diff_grad+=float(np.dot(m2,dm*dm))/vol
            radial+=M[i][j]*dm
            del dm
        diff_rad+=float(np.dot(radial,radial))/vol
        del radial
    del M,W,w,G,m2;gc.collect();Path("test_gradient.npy").unlink()
    Jmat=Js+Jo+Jb+Jd;Itot=Is+Io+Ib+Id
    Ivisc_integrated=-4*nu*diff_grad-8*nu*diff_rad
    def rel(a,b):return abs(a-b)/max(1,abs(a),abs(b))
    err=dict(J=rel(J,ref["J"]),Q=rel(Q,ref["Q"]),I=rel(I,ref["I"]),
        J_material=rel(Jmat,ref["Jdot_material_C_remainder"]),I_derivative=rel(Itot,ref["Idot"]),
        viscosity_I=rel(Id,Ivisc_integrated),rotation_I=abs(Io)/max(1,abs(Is),abs(Ib),abs(Id)))
    assert max(err.values())<(1e-5 if N==128 else 1e-8),(N,err,Jmat,Itot)
    assert Js>=0 and Id<=0 and rel(Js,2*Knorm)<1e-12
    Z=ref["Z"]
    terms={}
    for name,j,i in (("strain",Js,Is),("rotation",Jo,Io),("strain_gradient",Jb,Ib),("viscosity",Jd,Id)):
        terms[name]=dict(J_material=j,I_material=i,logY_contribution=4*j/J-2*i/I)
    other=ref["Ylog_pressure"]+ref["Ylog_S_squared"]+ref["Ylog_rotation_squared"]+ref["Ylog_S_viscosity"]+ref["Ylog_enstrophy"]
    ylog=other+sum(x["logY_contribution"] for x in terms.values())
    assert rel(ylog,ref["Y_log_rate"])<(1e-4 if N==128 else 1e-8),(N,ylog,ref["Y_log_rate"])
    return dict(N=N,t=ref["t"],J=J,I=I,Q=Q,Z=Z,terms=terms,J_material_total=Jmat,I_derivative=Itot,
        I_visc_independent=Ivisc_integrated,I_visc_gradient=-4*nu*diff_grad,I_visc_radial=-8*nu*diff_rad,
        strain_Cauchy_gap=Knorm-J*J/Q,other_logY_contributions=other,logY_total=ylog,relative_errors=err)
results=[]
with zipfile.ZipFile("reference.zip") as a:
    step=759;target=Path("checkpoint.npy")
    with a.open(member(a,f"mechanism256-output/state_{step:04d}.npy")) as src,target.open("wb") as dst:shutil.copyfileobj(src,dst)
    U0=np.load(target,mmap_mode="r");assert U0.shape==(3,256,256,129)
    for N in (128,256):
        if N==256:U=U0
        else:
            ids=np.r_[0:N//2,256-N//2:256]
            U=np.array(U0[:,ids,:,:][:,:,ids,:][:,:,:,:N//2+1],copy=True)*(N/256)**3
            k=fft.fftfreq(N,1/N);K=[k[:,None,None],k[None,:,None],fft.rfftfreq(N,1/N)[None,None,:]]
            U*=np.logical_and.reduce(np.broadcast_arrays(*[abs(v)<N/3 for v in K]))
        ref=next(r for r in old if r["N"]==N and abs(r["t"]-.759)<1e-12)
        r=measure(U,N,ref);results.append(r)
        print("MATERIAL_COMMUTATOR",json.dumps(r),flush=True)
        del U;gc.collect()
    del U0;target.unlink()
# Exact two-site abstract tensors (not asserted realizable as NS fields).
# m_i^2=w_i, strain eigenvalue gap=d_i; J=sum d_i w_i,
# K=sum d_i² w_i, I=sum w_i², B=sum d_i w_i².
# Combined strain term in log Y is 8(K/J-B/I), with no fixed sign.
domain=list(itertools.product(range(1,5),repeat=4))
def v(a,b,c,d):
    w=[F(a*a),F(b*b)];g=[F(c),F(d)]
    Q=sum(w);J=sum(x*y for x,y in zip(w,g));K=sum(x*y*y for x,y in zip(w,g))
    I=sum(x*x for x in w);B=sum(x*x*y for x,y in zip(w,g))
    return Q,J,K,I,B
queries=[
 ("strain_J_negative",lambda *x:v(*x)[2]<0,"UNSAT"),
 ("strain_Cauchy_gap_negative",lambda *x:(lambda Q,J,K,I,B:K*Q<J*J)(*v(*x)),"UNSAT"),
 ("combined_strain_logY_positive",lambda *x:(lambda Q,J,K,I,B:K*I>J*B)(*v(*x)),"SAT"),
 ("combined_strain_logY_negative",lambda *x:(lambda Q,J,K,I,B:K*I<J*B)(*v(*x)),"SAT"),
 ("combined_strain_logY_zero",lambda *x:(lambda Q,J,K,I,B:K*I==J*B)(*v(*x)),"SAT"),
 ("equal_gaps_nonzero_combined_strain",lambda a,b,c,d:c==d and (lambda Q,J,K,I,B:K*I!=J*B)(*v(a,b,c,d)),"UNSAT"),
 ("rotation_changes_squared_norm",lambda a,b,c,d:False,"UNSAT"),
 ("viscous_I_positive",lambda a,b,c,d:-4*F(a*a)*b*b-8*F(c*c)*d*d>0,"UNSAT")]
# Independent rational matrix check of rotation cancellation and derivative of J.
def mm(A,B):return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def tr(A):return [list(x) for x in zip(*A)]
def add(A,B):return [[A[i][j]+B[i][j] for j in range(3)] for i in range(3)]
def sub(A,B):return [[A[i][j]-B[i][j] for j in range(3)] for i in range(3)]
def dot(A,B):return sum(A[i][j]*B[i][j] for i,j in itertools.product(range(3),repeat=2))
for a,b,c,d in domain:
    S=[[F(a),F(b),0],[F(b),-F(a),0],[0,0,0]]
    O=[[0,-F(c),F(d)],[F(c),0,0],[-F(d),0,0]]
    M=[[F(a),F(b),0],[F(c),-F(a),F(d)],[0,F(b),0]]
    D=sub(mm(O,M),mm(M,O));g=sub(mm(S,M),mm(M,S))
    assert dot(M,D)==0
    for X in (D,g,M):
        Cdot=sub(add(mm(X,tr(M)),mm(M,tr(X))),add(mm(tr(X),M),mm(tr(M),X)))
        assert dot(S,Cdot)==2*dot(g,X)
# For the rotation query explicitly evaluate the same rational tensors instead of a constant predicate.
def badrot(a,b,c,d):
    O=[[0,-F(c),F(d)],[F(c),0,0],[-F(d),0,0]]
    M=[[F(a),F(b),0],[F(c),-F(a),F(d)],[0,F(b),0]]
    return dot(M,sub(mm(O,M),mm(M,O)))!=0
queries[6]=("rotation_changes_squared_norm",badrot,"UNSAT")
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
(out/"summary.json").write_text(json.dumps(dict(scope="periodic instantaneous ledger and abstract tensor controls; no global regularity claim",results=results,native=native),indent=2))
print("MATERIAL_COMMUTATOR39_VERIFIED",len(native),flush=True)
