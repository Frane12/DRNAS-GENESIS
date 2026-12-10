"""Orthogonal Fourier decomposition of C into strain-compatible, pressure-coupled,
and residual subspaces. Exact Hilbert-space inequality; finite periodic diagnostics."""
import csv,io,json,zipfile,hashlib,shutil,gc,math
from pathlib import Path
import numpy as np
from scipy import fft
out=Path("projection-output");out.mkdir(exist_ok=True)
def verify(path,digest):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
def member(a,name):
    x=[n for n in a.namelist() if n==name or n.endswith("/"+name)]
    assert len(x)==1,x
    return x[0]
verify("reference.zip","bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f")
verify("rotation40.zip","40a3e62e9321e644097f82c2196e7c956ae0c0ca6af70ac4ebb6dd2dcb71c304")
verify("variance37.zip","1d0bd4e6a6a80c0c60ccf95cd0fbaa87f44b7c172680c7455be73f1f76a09ce8")
with zipfile.ZipFile("rotation40.zip") as a:modes=json.loads(a.read(member(a,"summary.json")))["modes"][0]
with zipfile.ZipFile("variance37.zip") as a:old=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(member(a,"checkpoints.csv")).decode()))]
def freq(n):
    k=fft.fftfreq(n,1/n)
    return [k[:,None,None],k[None,:,None],fft.rfftfreq(n,1/n)[None,None,:]]
def calc(U,n,t,label):
    K=freq(n);q=sum(x*x for x in K);m=3*n//2;vol=m**3;KM=freq(m)
    qm=sum(x*x for x in KM);root=np.sqrt(np.where(qm>0,qm,1));e=[x/root for x in KM]
    w=np.ones(m//2+1);w[1:-1]=2
    wn=np.ones(n//2+1);wn[1:-1]=2
    def ip(v):
        b=np.zeros((m,m,m//2+1),complex);j=(m-n)//2
        b[j:j+n,j:j+n,:n//2+1]=fft.fftshift(v,axes=(0,1))
        b=fft.ifftshift(b,axes=(0,1))*(m/n)**3
        return fft.irfftn(b,s=(m,)*3,workers=2).reshape(-1)
    def ft(v):return fft.rfftn(v.reshape((m,)*3),workers=2)
    def inner(a,b):return float(np.sum(np.real(np.conj(a)*b)*w))/vol**2
    W=[1j*(K[(i+1)%3]*U[(i+2)%3]-K[(i+2)%3]*U[(i+1)%3]) for i in range(3)]
    A=np.empty((3,3,vol));M=np.empty_like(A)
    for i in range(3):
        for j in range(3):
            A[i,j]=ip(1j*K[j]*U[i]);M[i,j]=ip(1j*K[j]*W[i])
    C=np.empty_like(A);src=np.empty(vol);J=I=Zcheck=Qcheck=0.
    for l in range(0,vol,32768):
        h=min(l+32768,vol);sl=slice(l,h)
        a=A[:,:,sl].transpose(2,0,1);b=M[:,:,sl].transpose(2,0,1)
        at=a.transpose(0,2,1);bt=b.transpose(0,2,1);s=.5*(a+at)
        c=b@bt-bt@b
        C[:,:,sl]=c.transpose(1,2,0)
        src[sl]=np.sum(a*at,axis=(1,2))
        J+=np.sum(s*c)/vol;Zcheck+=np.sum(s*s)/vol
        qlocal=np.sum(b*b,axis=(1,2));I+=np.sum(qlocal**2)/vol;Qcheck+=np.sum(qlocal)/vol
    del A,M,W;gc.collect()
    Z=.5*sum(float(np.sum(abs(U[i])**2*q*wn))/n**6 for i in range(3))
    Q=sum(float(np.sum(abs(U[i])**2*q*q*wn))/n**6 for i in range(3))
    assert abs(Zcheck/Z-1)<1e-10 and abs(Qcheck/Q-1)<1e-10
    v=np.zeros((3,m,m,m//2+1),complex);C2=meanC2=0.
    for i in range(3):
        for j in range(i,3):
            c=ft(C[i,j]);factor=1 if i==j else 2
            C2+=factor*inner(c,c);meanC2+=factor*abs(c[0,0,0])**2/vol**2
            v[i]+=c*e[j]
            if j!=i:v[j]+=c*e[i]
    del C
    h=sum(e[i]*v[i] for i in range(3))
    shear=2*sum(inner(v[i]-e[i]*h,v[i]-e[i]*h) for i in range(3))
    longitudinal=1.5*inner(h,h)
    residual=C2-shear-longitudinal-meanC2
    srcf=ft(src);srcf[0,0,0]=0
    bp=inner(srcf,h);pressure_bound=math.sqrt(2/3*inner(srcf,srcf)*C2)
    alpha=J/math.sqrt(Z*C2);eta=math.sqrt(max(0,shear/C2));gamma=math.sqrt(max(0,longitudinal/C2))
    epsilon=abs(bp)/pressure_bound
    assert residual>=-1e-9*C2
    assert abs(alpha)<=eta+1e-9 and epsilon<=gamma+1e-9
    assert alpha*alpha+epsilon*epsilon<=1+1e-9
    beta=math.sqrt(C2/(2*I));Y=(max(0,alpha)*beta)**4*Z
    assert abs(Y-max(0,J)**4/(4*Z*I**2))<1e-9*max(1,Y)
    r=dict(label=label,N=n,t=t,J=J,Z=Z,Q=Q,I=I,C2=C2,alpha=alpha,beta=beta,Y=Y,
       strain_compatible_fraction=shear/C2,pressure_coupled_fraction=longitudinal/C2,
       residual_fraction=residual/C2,mean_fraction=meanC2/C2,
       strain_compatibility_eta=eta,pressure_geometry_gamma=gamma,
       strain_alignment_with_projected_C=alpha/eta if eta>0 else 0,
       pressure_alignment_with_projected_C=epsilon/gamma if gamma>0 else 0,
       pressure_contribution=bp,pressure_bound=pressure_bound,pressure_efficiency=epsilon,
       joint_alignment_square=alpha*alpha+epsilon*epsilon,
       alpha_bound_slack=eta-abs(alpha),pressure_bound_slack=gamma-epsilon)
    print("STRAIN_PROJECTION",json.dumps(r),flush=True);return r
def early(n,nu):
    K=np.array(np.broadcast_arrays(*freq(n)));q=np.sum(K*K,axis=0);safe=np.where(q>0,q,1)
    mask=np.logical_and.reduce(abs(K)<n/3,axis=0)
    def ft(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)
    def ir(x):return fft.irfftn(x,s=(n,)*3,axes=(-3,-2,-1),workers=2)
    def project(x):return (x-K*np.sum(K*x,axis=0)/safe)*mask
    def rhs(x):
        w=1j*np.cross(K,x,axisa=0,axisb=0,axisc=0)
        return project(ft(np.cross(ir(x),ir(w),axisa=0,axisb=0,axisc=0)))-nu*q*x
    x=np.arange(n)*2*np.pi/n;X=np.broadcast_arrays(x[:,None,None],x[None,:,None],x[None,None,:]);u=np.zeros((3,n,n,n))
    for k,b,typ in modes:u+=4*np.array(b)[:,None,None,None]*(np.sin if typ==0 else np.cos)(sum(i*j for i,j in zip(k,X)))
    U=project(ft(u));rows=[];dt=.0005
    for step in range(61):
        if step in (0,10,20,23,29,30,40,44,60):rows.append(calc(U,n,step*dt,f"fieldA_nu{nu}"))
        if step==60:break
        k1=rhs(U);k2=rhs(U+dt*k1/2);k3=rhs(U+dt*k2/2);k4=rhs(U+dt*k3)
        U=project(U+dt*(k1+2*k2+2*k3+k4)/6)
    return rows
results=early(48,.08)+early(48,.02)
with zipfile.ZipFile("reference.zip") as a:
    for step in (758,759,760):
        target=Path("checkpoint.npy")
        with a.open(member(a,f"mechanism256-output/state_{step:04d}.npy")) as src,target.open("wb") as dst:shutil.copyfileobj(src,dst)
        U0=np.load(target,mmap_mode="r");n=128;ids=np.r_[0:n//2,256-n//2:256]
        U=np.array(U0[:,ids,:,:][:,:,ids,:][:,:,:,:n//2+1],copy=True)*(n/256)**3
        K=freq(n);U*=np.logical_and.reduce(np.broadcast_arrays(*[abs(v)<n/3 for v in K]))
        r=calc(U,n,step*.001,"reference256_truncated128")
        # Previous #37 center checkpoint has independent 128 diagnostics.
        if step==759:
            ref=next(x for x in old if x["N"]==128 and abs(x["t"]-.759)<1e-10)
            assert abs(r["J"]/ref["J"]-1)<1e-8
            # old quartic quadrature was unpadded; allow a small difference.
            assert abs(r["C2"]/ref["commutator_L2_squared"]-1)<1e-5
        results.append(r);del U,U0;target.unlink();gc.collect()
with (out/"trace.csv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
(out/"summary.json").write_text(json.dumps(dict(scope="orthogonal Fourier geometry and finite periodic snapshots; no sign theorem or global proof",results=results),indent=2))
print("STRAIN_PROJECTION43_VERIFIED",len(results),flush=True)
