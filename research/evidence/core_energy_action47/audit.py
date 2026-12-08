"""Energy-orthogonal square completion and directional action. Finite periodic diagnostics, not a global regularity proof."""
import csv,io,json,zipfile,hashlib,math,itertools,subprocess,sys,shutil,gc
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy import fft
out=Path("energy-action-output");out.mkdir(exist_ok=True)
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
        # Complete the square in the energy-orthogonal direction.
        k0=Z/E;H=Q-2*Z*Z/E;N2=inner(V,V)
        Xperp=(X-k0)*U
        assert H>=-1e-10 and abs(inner(Xperp,Xperp)-H)<1e-8*max(1,H)
        assert abs(inner(U,V))<1e-8*max(1,N2)
        floor=2*nu*Z/E
        full_action=N2/(4*nu*Z)
        residual=nu*inner(Xperp-V/(2*nu),Xperp-V/(2*nu))/Z
        fexact=(P-nu*Q)/Z
        assert abs(fexact-(full_action-floor-residual))<1e-8*max(1,abs(fexact),full_action)
        projected_N2=P*P/H if H>1e-12*Q else 0.
        assert projected_N2<=N2+1e-8*max(1,N2)
        action=projected_N2/(4*nu*Z)
        mismatch=nu/Z*(math.sqrt(max(H,0))-P/(2*nu*math.sqrt(H)))**2 if H>1e-12*Q else 0.
        if H>1e-12*Q:assert abs(fexact-(action-floor-mismatch))<1e-8*max(1,action)
        positive_action=action if P>0 else 0.
        upper=max(0,positive_action-floor)
        assert max(0,fexact)<=upper+1e-8*max(1,upper)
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
        return dict(label=label,N=n,nu=nu,t=t,N2=N2,H=H,k0=k0,full_action=full_action,directional_action=action,positive_directional_action=positive_action,alignment_fraction=projected_N2/N2 if N2>0 else 0.,dissipation_floor=floor,full_square_residual=residual,directional_square_residual=mismatch,active_upper=upper,E=E,Z=Z,Q=Q,L=L,P=P,J=J,D=D,kappa=kappa,v=v,p=p,d=d,b=b,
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
            r=measure(U,step*dt,f"field{field}_nu{nu}");rows.append(r);print("ENERGY_ACTION",json.dumps(r),flush=True)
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
        ref=next(x for x in old if x["N"]==256 and abs(x["t"]-step*.001)<1e-10)
        assert abs(r["J"]-ref["J"])/max(1,abs(ref["J"]))<1e-8
        assert abs(r["Z"]-ref["Z"])/max(1,abs(ref["Z"]))<1e-8
        results.append(r);print("TRANSFER_ELLIPSE",json.dumps(r),flush=True)
        del U,U0,K,X,ft,project,rhs,measure;target.unlink();gc.collect()
with (out/"trace.csv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)

# Scalar directional action is available on archived traces without recomputing N.
def replay(label,path,digest,nu):
    verify(path,digest)
    with zipfile.ZipFile(path) as a:
        g=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(io.StringIO(a.read(member(a,"trace.csv")).decode()))]
    rows=[]
    for r in g:
        E,Z,Q,P=r["E"],r["Z"],r["Q"],r["P"]
        H=Q-2*Z*Z/E
        assert H>0
        f=(P-nu*Q)/Z
        A=P*P/(4*nu*Z*H)
        floor=2*nu*Z/E
        defect=(math.sqrt(nu*H/Z)-P/(2*math.sqrt(nu*Z*H)))**2
        upper=max(0,(A if P>0 else 0)-floor)
        assert abs(f-(A-floor-defect))<1e-8*max(1,A)
        assert max(0,f)<=upper+1e-8*max(1,upper)
        rows.append(dict(t=r["t"],E=E,Z=Z,Q=Q,P=P,f=f,H=H,
            chi=E*Q/(2*Z*Z),directional_action=A,positive_upper=upper,floor=floor,
            directional_residual=defect,tailQ=r["tailQ"],tailL=r["tailL"]))
    def integ(fn):
        return sum((b["t"]-a["t"])*(fn(a)+fn(b))/2 for a,b in zip(rows,rows[1:]))
    v=dict(label=label,nu=nu,samples=len(rows),T=rows[-1]["t"],
        integral_directional_action=integ(lambda r:r["directional_action"]),
        integral_floor=integ(lambda r:r["floor"]),
        integral_residual=integ(lambda r:r["directional_residual"]),
        integral_positive_upper=integ(lambda r:r["positive_upper"]),
        integral_positive_f=integ(lambda r:max(0,r["f"])),
        log_Z_gain=math.log(rows[-1]["Z"]/rows[0]["Z"]),
        signed_rate_integral=integ(lambda r:r["f"]),
        log_E_ratio=math.log(rows[0]["E"]/rows[-1]["E"]),
        max_tailQ=max(r["tailQ"] for r in rows),max_tailL=max(r["tailL"] for r in rows))
    with (out/(label+".csv")).open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print("ENERGY_ACTION_REPLAY",json.dumps(v),flush=True);return v
replays=[replay("A96_nu008","a96.zip","aed3e71959987b98ecd5552b8778c380b302fc1f9180a1884c93ca37778da9bb",.08),
    replay("A96_nu002","a96low.zip","adba5247078963c1e5f58374b81fa66d1b8b8b42e57fcb99140cb8be273ad195",.02)]
# Exact Hilbert-space fixtures. Three distinct spectral frequencies, rational
# normalized velocity energy weights and an energy-orthogonal nonlinear vector.
domain=list(itertools.product(range(4),repeat=4))
def vals(a,b,c,d):
    u=[F(a+1),F(b+1),F(1)];x=[F(1),F(2),F(4)]
    N=[F(c-1),F(d-1),-u[0]*F(c-1)-u[1]*F(d-1)]
    nu=F(1,2)
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    E=dot(u,u)/2;Xu=[x*y for x,y in zip(x,u)];Z=dot(u,Xu)/2
    Q=dot(Xu,Xu);P=dot(Xu,N);N2=dot(N,N);H=Q-2*Z*Z/E
    w=[x-Z/E*y for x,y in zip(Xu,u)]
    assert dot(u,N)==0 and dot(w,w)==H and H>0
    f=(P-nu*Q)/Z;floor=2*nu*Z/E;A=N2/(4*nu*Z)
    res=nu/Z*sum((x-y/(2*nu))**2 for x,y in zip(w,N))
    dirA=P*P/(4*nu*Z*H)
    dirres=(nu*H-P+P*P/(4*nu*H))/Z
    assert f==A-floor-res==dirA-floor-dirres
    return dict(f=f,floor=floor,A=A,res=res,dirA=dirA,dirres=dirres,P=P,N2=N2,H=H,Z=Z)
queries=[
 ("energy_square_identity_failure",lambda *x:(lambda r:r["f"]!=r["A"]-r["floor"]-r["res"])(vals(*x)),"UNSAT"),
 ("directional_square_identity_failure",lambda *x:(lambda r:r["f"]!=r["dirA"]-r["floor"]-r["dirres"])(vals(*x)),"UNSAT"),
 ("directional_action_exceeds_total",lambda *x:(lambda r:r["dirA"]>r["A"])(vals(*x)),"UNSAT"),
 ("positive_growth_beyond_directional_bound",lambda *x:(lambda r:max(0,r["f"])>max(0,(r["dirA"] if r["P"]>0 else 0)-r["floor"]))(vals(*x)),"UNSAT"),
 ("total_action_positive_but_decay",lambda *x:(lambda r:r["A"]>0 and r["f"]<0)(vals(*x)),"SAT"),
 ("directional_residual_positive",lambda *x:vals(*x)["dirres"]>0,"SAT")]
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
(out/"summary.json").write_text(json.dumps(dict(scope="analytic square identity, finite periodic diagnostics and exact rational Hilbert fixtures; global UNKNOWN",rows=results,replays=replays,native=native),indent=2))
print("ENERGY_ACTION47_VERIFIED",len(results),len(replays),len(native),flush=True)
