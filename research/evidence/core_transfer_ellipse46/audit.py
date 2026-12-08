"""Shared spectral production ellipse for enstrophy and palinstrophy.
Exact Hilbert identities, finite periodic fields and arithmetic; no global proof."""
import csv,io,json,zipfile,hashlib,math,itertools,subprocess,sys,shutil,gc
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy import fft
out=Path("transfer-ellipse-output");out.mkdir(exist_ok=True)
def verify(path,digest):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
def member(a,name):
    x=[n for n in a.namelist() if n==name or n.endswith("/"+name)]
    assert len(x)==1,x
    return x[0]
verify("reference.zip","bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f")
verify("rotation40.zip","40a3e62e9321e644097f82c2196e7c956ae0c0ca6af70ac4ebb6dd2dcb71c304")
verify("variance37.zip","1d0bd4e6a6a80c0c60ccf95cd0fbaa87f44b7c172680c7455be73f1f76a09ce8")
with zipfile.ZipFile("rotation40.zip") as a:modes=json.loads(a.read(member(a,"summary.json")))["modes"]
with zipfile.ZipFile("variance37.zip") as a:old=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(member(a,"checkpoints.csv")).decode()))]
def setup(n,nu):
    k=fft.fftfreq(n,1/n)
    K=np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]))
    X=np.sum(K*K,axis=0);safe=np.where(X>0,X,1)
    mask=np.logical_and.reduce(abs(K)<n/3,axis=0)
    w=np.ones(n//2+1);w[1:-1]=2
    def ft(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)
    def ir(x):return fft.irfftn(x,s=(n,)*3,axes=(-3,-2,-1),workers=2)
    def project(x):return (x-K*np.sum(K*x,axis=0)/safe)*mask
    def N(U):
        W=1j*np.cross(K,U,axisa=0,axisb=0,axisc=0)
        return project(ft(np.cross(ir(U),ir(W),axisa=0,axisb=0,axisc=0)))
    def rhs(U):return N(U)-nu*X*U
    def inner(A,B,m=1):return float(np.sum(np.real(np.conj(A)*B)*m*w))/n**6
    def measure(U,t,label):
        V=N(U)
        E=inner(U,U)/2;Z=inner(U,U,X)/2;Q=inner(U,U,X**2);L=inner(U,U,X**3)
        P=inner(U,V,X);J=inner(U,V,X**2);D=inner(V,V,X)
        # Exact Hilbert vectors g=X^(1/2)u and h=(X-kappa)g.
        kappa=Q/(2*Z);v=2*Z*L/Q**2-1
        p=P/(2*Z);d=(J-kappa*P)/Q;b=D/(2*Z)
        assert v>=-1e-10
        assert abs(inner(U,V))/max(1,math.sqrt(2*E*inner(V,V)))<1e-10
        cost=p*p+(d*d/v if v>1e-14 else 0)
        assert cost<=b+1e-10*max(1,b)
        assert v>1e-14 or abs(d)<1e-8
        f=2*(p-nu*kappa);q=J/Q-nu*L/Q
        assert abs(q-(f/2+d-nu*kappa*v))<1e-9*max(1,abs(q))
        # Also remove the energy direction X^(-1/2)u from the Hilbert basis.
        # All inspected fields have zero mean; N is orthogonal to that direction.
        inv=np.where(X>0,1/safe,0)
        a0=inner(U,U,inv);a1=2*E;a2=2*Z
        aa=a2-a1*a1/a0
        # inner(g,h)=0; energy direction inner(X^-1/2 u,h)=2Z-kappa*2E.
        eh=a2-kappa*a1
        bb=L-Q*Q/a2-eh*eh/a0
        ab=-a1*eh/a0
        determinant=aa*bb-ab*ab
        augmented_cost=None
        if determinant>1e-12*max(1,aa*bb):
            j=J-kappa*P
            augmented_cost=(bb*P*P-2*ab*P*j+aa*j*j)/determinant
            assert augmented_cost<=D+1e-8*max(1,D)
            assert augmented_cost+1e-8*max(1,D)>=a2*cost
        # Upper bound on common positive growth by support functions of ellipse.
        bounds=[]
        for w0 in np.linspace(0,1,101):
            c1=1+w0;c2=1-w0
            bounds.append(max(0,math.sqrt(b*(c1*c1+v*c2*c2))-nu*kappa*(c1+v*c2)))
        overlap=min(max(0,f),max(0,q))
        upper=min(bounds)
        assert overlap<=upper+1e-9*max(1,upper)
        m=max(0,max(0,f)-max(0,q))
        # f_+ and q_+ split without counting their common part twice.
        assert abs(max(0,f)-overlap-m)<1e-9
        # Exact ellipse implies bounds on positive excess with measured covariance d.
        fupper=2*max(0,math.sqrt(max(0,b-(d*d/v if v>1e-14 else 0)))-nu*kappa)
        assert max(0,f)<=fupper+1e-9*max(1,fupper)
        return dict(label=label,N=n,nu=nu,t=t,E=E,Z=Z,Q=Q,L=L,P=P,J=J,D=D,kappa=kappa,v=v,p=p,d=d,b=b,
            ellipse_fraction=cost/b if b>0 else 0,
            energy_projected_fraction=augmented_cost/D if augmented_cost is not None and D>0 else None,
            p_fraction=p*p/b if b>0 else 0,covariance_fraction=d*d/(v*b) if v>1e-14 and b>0 else 0,
            f=f,q=q,overlap=overlap,mismatch=m,overlap_upper=upper,positive_f_upper=fupper,
            tailQ=inner(U,U,X**2*(X>=(n/4)**2))/Q)
    return K,X,ft,project,rhs,measure
def early(field,nu):
    n=48;K,X,ft,project,rhs,measure=setup(n,nu)
    x=np.arange(n)*2*np.pi/n;grid=np.broadcast_arrays(x[:,None,None],x[None,:,None],x[None,None,:])
    u=np.zeros((3,n,n,n))
    for k,b,typ in modes[field]:u+=4*np.array(b)[:,None,None,None]*(np.sin if typ==0 else np.cos)(sum(i*j for i,j in zip(k,grid)))
    U=project(ft(u));del u
    dt=.0005;rows=[]
    for step in range(201):
        if step in (0,10,20,29,30,44,60,80,100,120,140,145,150,160,180,200):
            r=measure(U,step*dt,f"field{field}_nu{nu}");rows.append(r);print("TRANSFER_ELLIPSE",json.dumps(r),flush=True)
        if step==200:break
        k1=rhs(U);k2=rhs(U+dt*k1/2);k3=rhs(U+dt*k2/2);k4=rhs(U+dt*k3)
        U=project(U+dt*(k1+2*k2+2*k3+k4)/6)
    return rows
results=early(0,.08)+early(0,.02)+early(1,.08)
with zipfile.ZipFile("reference.zip") as a:
    for step in (758,759,760):
        target=Path("checkpoint.npy")
        with a.open(member(a,f"mechanism256-output/state_{step:04d}.npy")) as src,target.open("wb") as dst:shutil.copyfileobj(src,dst)
        U0=np.load(target,mmap_mode="r");n=128;ids=np.r_[0:n//2,256-n//2:256]
        U=np.array(U0[:,ids,:,:][:,:,ids,:][:,:,:,:n//2+1],copy=True)*(n/256)**3
        K,X,ft,project,rhs,measure=setup(n,.08)
        U=project(U);r=measure(U,step*.001,"reference256_truncated128")
        ref=next(x for x in old if x["N"]==128 and abs(x["t"]-step*.001)<1e-10)
        assert abs(r["J"]-ref["J"])/max(1,abs(ref["J"]))<1e-8
        assert abs(r["Z"]-ref["Z"])/max(1,abs(ref["Z"]))<1e-8
        results.append(r);print("TRANSFER_ELLIPSE",json.dumps(r),flush=True)
        del U,U0,K,X,ft,project,rhs,measure;target.unlink();gc.collect()
with (out/"trace.csv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
# Exact rational finite checks: g,h orthogonal in a Hilbert space, with shared forcing coordinates.
domain=list(itertools.product(range(4),repeat=4))
def vals(a,b,c,d):
    v=F(a+1);p=F(b-1);j=F(c-1);D=p*p+j*j/v+F(d)
    k=F(1);nu=F(1,2)
    f=2*(p-nu*k);q=p+j-nu*k*(1+v)
    ov=min(max(0,f),max(0,q));m=max(0,max(0,f)-max(0,q))
    return v,p,j,D,k,nu,f,q,ov,m
queries=[
 ("ellipse_failure",lambda *x:(lambda v,p,j,D,*_:p*p+j*j/v>D)(*vals(*x)),"UNSAT"),
 ("relative_rate_identity_failure",lambda *x:(lambda v,p,j,D,k,nu,f,q,*_:q!=f/2+j-nu*k*v)(*vals(*x)),"UNSAT"),
 ("positive_f_split_failure",lambda *x:(lambda v,p,j,D,k,nu,f,q,ov,m:max(0,f)!=ov+m)(*vals(*x)),"UNSAT"),
 ("both_growth_with_mismatch",lambda *x:(lambda v,p,j,D,k,nu,f,q,ov,m:f>0 and q>0 and m>0)(*vals(*x)),"SAT"),
 ("both_growth_without_mismatch",lambda *x:(lambda v,p,j,D,k,nu,f,q,ov,m:f>0 and q>=f)(*vals(*x)),"SAT"),
 ("positive_f_nonpositive_q",lambda *x:(lambda v,p,j,D,k,nu,f,q,ov,m:f>0 and q<=0)(*vals(*x)),"SAT"),
 ("positive_overlap_beyond_linear_bound",lambda *x:(lambda v,p,j,D,k,nu,f,q,ov,m:ov>max(0,(f+q)/2))(*vals(*x)),"UNSAT"),
 ("matched_growth_without_covariance_cost",lambda *x:(lambda v,p,j,D,k,nu,f,q,ov,m:f>0 and q>=f and D<p*p+(f/2+nu*k*v)**2/v)(*vals(*x)),"UNSAT")]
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
(out/"summary.json").write_text(json.dumps(dict(scope="projected periodic Galerkin transfer diagnostics, exact Hilbert inequality and finite fixtures; no uniform time estimate",rows=results,native=native),indent=2))
print("TRANSFER_ELLIPSE46_VERIFIED",len(results),len(native),flush=True)
