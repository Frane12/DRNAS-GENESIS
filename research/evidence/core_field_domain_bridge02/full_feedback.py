import os,json
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
n=int(os.environ["N"]);nu=float(os.environ["NU"]);dt=float(os.environ["DT"]);family=os.environ["FAMILY"];T=float(os.environ["TEND"])
out=Path("evidence");out.mkdir(exist_ok=True)
k=fft.fftfreq(n,1/n);K=np.array(np.meshgrid(k,k,fft.rfftfreq(n,1/n),indexing="ij"));q=(K*K).sum(0);safe=np.where(q>0,q,1);mask=np.all(abs(K)<n/3,axis=0)
def ft(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)
def ir(x):return fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),workers=2)
def proj(a):return (a-K*(K*a).sum(0)/safe)*mask
def sym(A):return (A+A.swapaxes(-1,-2))/2
def inner(A,B):return np.sum(A*B,axis=(-1,-2))
def normalized(F):
    C=F@F.swapaxes(-1,-2)
    return C/np.trace(C,axis1=-2,axis2=-1)[...,None,None]
def L(B,C):return C@B+B@C.swapaxes(-1,-2)-2*inner(sym(C),B)[...,None,None]*B
def Klocal(B,A,X):
    S=sym(A)
    return A@X+X@A.swapaxes(-1,-2)-2*inner(S,X)[...,None,None]*B-2*inner(S,B)[...,None,None]*X
def budget(B,A,dA,G):
    source=np.stack([L(B,dA[...,j]) for j in range(3)],-1)
    local=np.stack([Klocal(B,A,G[...,j]) for j in range(3)],-1)
    compression=-np.einsum("nlk,nijl->nijk",A,G)
    return source,local,compression
m=int(os.environ.get("M","8"));eps=float(os.environ.get("EPS","0.001"));grid=2*np.pi*np.arange(m)/m
base=np.stack(np.meshgrid(grid,grid,grid,indexing="ij"),-1).reshape(-1,3)
N=len(base);offset=np.concatenate([np.zeros((1,3)),eps*np.eye(3),-eps*np.eye(3)])
pos=(base[None]+offset[:,None])%(2*np.pi);F=np.tile(np.eye(3),(7,N,1,1));G=np.zeros((N,3,3,3))
def fields(a,pos,second=True):
    u=ir(a)
    A=np.stack([ir(1j*K[j]*a) for j in range(3)],axis=1)
    coords=pos.reshape(-1,3).T*n/(2*np.pi)
    def ip(v,c=coords):return map_coordinates(v,c,order=3,mode="grid-wrap")
    v=np.stack([ip(z) for z in u],1).reshape(pos.shape)
    Ap=np.stack([ip(A[i,j]) for i in range(3) for j in range(3)],1).reshape(pos.shape[:-1]+(3,3))
    adv=np.einsum("j...,ij...->i...",u,A)
    ar=-proj(ft(adv))-nu*q*a
    if not second:return ar,v,Ap
    c=coords[:,:N];dA=np.empty((N,3,3,3))
    for j in range(3):
        for l in range(j,3):
            z=ir(-K[j]*K[l]*a)
            for i in range(3):dA[:,i,j,l]=dA[:,i,l,j]=ip(z[i],c)
    return ar,v,Ap,dA
def rhs(a,pos,F,G):
    ar,v,A,dA=fields(a,pos)
    B=normalized(F[0]);parts=budget(B,A[0],dA,G)
    return ar,v,A@F,sum(parts)
def pressure_and_residual(a,x):
    nn=2*n;kk=fft.fftfreq(nn,1/nn);KD=np.array(np.meshgrid(kk,kk,fft.rfftfreq(nn,1/nn),indexing="ij"))
    qd=(KD*KD).sum(0);sd=np.where(qd>0,qd,1)
    ix=np.rint(fft.fftfreq(n,1/n)).astype(int)%nn;iz=np.arange(n//2+1)
    ah=np.zeros((3,nn,nn,nn//2+1),complex);ah[:,ix[:,None,None],ix[None,:,None],iz[None,None,:]]=8*a
    def ii(z):return fft.irfftn(z,s=(nn,nn,nn),axes=(-3,-2,-1),workers=2)
    u=ii(ah);adv=np.zeros_like(u)
    for j in range(3):adv+=u[j]*ii(1j*KD[j]*ah)
    advh=fft.rfftn(adv,axes=(-3,-2,-1),workers=2)
    ph=1j*np.sum(KD*advh,axis=0)/sd;ph[0,0,0]=0
    # Residual of the actual finite Galerkin evolution with full finite-field pressure.
    adv0=ir(a)
    A0=np.stack([ir(1j*K[j]*a) for j in range(3)],axis=1)
    ar=-proj(ft(np.einsum("j...,ij...->i...",adv0,A0)))-nu*q*a
    ahdot=np.zeros_like(ah);ahdot[:,ix[:,None,None],ix[None,:,None],iz[None,None,:]]=8*ar
    res=ahdot+advh+1j*KD*ph+nu*qd*ah
    # Interpolate velocity viscous derivatives on the original DNS grid to
    # match the interpolation used by the direct ODE. Pressure and residual use 2N.
    coords=x.T*nn/(2*np.pi)
    def ip(z):return map_coordinates(ii(z),coords,order=3,mode="grid-wrap")
    H=np.empty((N,3,3));dH=np.empty((N,3,3,3))
    for i in range(3):
        for j in range(i,3):
            z=-KD[i]*KD[j]*ph;H[:,i,j]=H[:,j,i]=ip(z)
            for l in range(3):dH[:,i,j,l]=dH[:,j,i,l]=ip(1j*KD[l]*z)
    Cg=np.empty((N,3,3));dCg=np.empty((N,3,3,3))
    for j in range(3):
        for i in range(3):
            z=1j*KD[j]*res[i];Cg[:,i,j]=ip(z)
            for l in range(3):dCg[:,i,j,l]=ip(1j*KD[l]*z)
    return H,dH,Cg,dCg
def viscous_derivatives(a,x):
    coords=x.T*n/(2*np.pi)
    def ip(z):return map_coordinates(ir(z),coords,order=3,mode="grid-wrap")
    v=np.empty((N,3,3));dv=np.empty((N,3,3,3))
    for i in range(3):
        for j in range(3):
            z=-nu*q*1j*K[j]*a[i];v[:,i,j]=ip(z)
            for l in range(3):dv[:,i,j,l]=ip(1j*K[l]*z)
    return v,dv
def acceleration(B,A,dA,G,H,dH,Cg,dCg,V,dV):
    S=sym(A);Bd=L(B,A);Gd=sum(budget(B,A,dA,G))
    Cn=-A@A
    dCn=np.stack([-dA[...,j]@A-A@dA[...,j] for j in range(3)],-1)
    C=-H+V+Cn+Cg
    dC=-dH+dV+dCn+dCg
    comm=-np.einsum("nlk,nijl->nijk",A,dA)
    # Derivative of the source with respect to B; derivative of local terms
    # with respect to B; and the transport commutator of dA.
    kinematic=np.stack([Klocal(B,dA[...,j],Bd)-2*inner(S,G[...,j])[...,None,None]*Bd-2*inner(S,Bd)[...,None,None]*G[...,j]+L(B,comm[...,j]) for j in range(3)],-1)
    kinematic+=sum(budget(B,A,np.zeros_like(dA),Gd))
    pieces=[sum(budget(B,-H,-dH,G)),sum(budget(B,V,dV,G)),sum(budget(B,Cn,dCn,G)),sum(budget(B,Cg,dCg,G)),kinematic]
    # Independent complex-step chain-rule check of the split.
    e=1e-25
    full=np.imag(sum(budget(B+1j*e*Bd,A+1j*e*C,dA+1j*e*(dC+comm),G+1j*e*Gd)))/e
    diff=np.linalg.norm(full-sum(pieces))/max(1.,np.linalg.norm(full))
    assert diff<1e-10,(diff,)
    contraction=lambda Y:2*np.sum(G*Y,axis=(1,2,3))
    rates=np.stack([contraction(z) for z in pieces],axis=1)
    rates[:,4]+=2*np.sum(Gd*Gd,axis=(1,2,3))
    total=2*np.sum(Gd*Gd,axis=(1,2,3))+contraction(full)
    assert np.linalg.norm(total-rates.sum(1))/max(1.,np.linalg.norm(total))<1e-10
    return rates,total,diff
def diagnostics(a,pos,F,G,t):
    _,_,A,dA=fields(a,pos);A=A[0];B=normalized(F[0]);parts=budget(B,A,dA,G)
    H,dH,Cg,dCg=pressure_and_residual(a,pos[0])
    V,dV=viscous_derivatives(a,pos[0])
    acc,acc_total,chain_defect=acceleration(B,A,dA,G,H,dH,Cg,dCg,V,dV)
    pg=sum(budget(B,-H,-dH,G))
    # independent finite differences of nearby trajectories, initially separated by eps
    Bsat=normalized(F);da=np.moveaxis((Bsat[1:4]-Bsat[4:7])/(2*eps),0,-1)
    Gfd=np.einsum("nija,nak->nijk",da,np.linalg.inv(F[0]))
    W=np.sum(G*G,axis=(1,2,3));Wfd=np.sum(Gfd*Gfd,axis=(1,2,3));S=sym(A)
    D=2*nu*inner(S,S)
    U,s,_=np.linalg.svd(F[0]);R=(s[:,0]/s[:,-1])**2
    rateparts=np.stack([2*np.sum(G*p,axis=(1,2,3)) for p in parts],1)
    press=2*np.sum(G*pg,axis=(1,2,3))
    err=np.sqrt(np.mean(np.sum((G-Gfd)**2,axis=(1,2,3))))/max(np.sqrt(np.mean(W)),1e-30)
    rw=np.ones(n//2+1);rw[1:-1]=2
    Qtail=float(np.sum(abs(a)**2*q*q*(q>=(n/4)**2)*rw)/max(np.sum(abs(a)**2*q*q*rw),1e-30))
    maxdet=float(np.max(abs(np.linalg.det(F)-1)))
    row=dict(t=t,W=float(W.mean()),Wfd=float(Wfd.mean()),gradient_fd_relative= float(err),source=float(rateparts[:,0].mean()),local=float(rateparts[:,1].mean()),compression=float(rateparts[:,2].mean()),rate=float(rateparts.sum(1).mean()),pressure_acceleration=float(press.mean()),pressure_positive_fraction=float(np.mean(press>0)),D=float(D.mean()),maxR=float(R.max()),Qtail=Qtail,maxdet=maxdet,max_traceG=float(np.max(abs(np.trace(G,axis1=1,axis2=2)))))
    row.update(acc_pressure=float(acc[:,0].mean()),acc_viscosity=float(acc[:,1].mean()),acc_nonlinear=float(acc[:,2].mean()),acc_projection=float(acc[:,3].mean()),acc_kinematic=float(acc[:,4].mean()),acc_total=float(acc_total.mean()),acc_chain_defect=float(chain_defect),acc_rms=np.sqrt(np.mean(acc*acc,axis=0)).tolist())
    assert np.allclose(acc[:,0],press,rtol=1e-9,atol=1e-8)
    if family=="shear":
        h=-np.expm1(-nu*t)/nu;y=base[:,1];f=h*np.cos(y);fp=-h*np.sin(y)
        C=np.tile(np.eye(3),(N,1,1));C[:,0,0]+=f*f;C[:,0,1]=C[:,1,0]=f
        dC=np.zeros_like(C);dC[:,0,0]=2*f*fp;dC[:,0,1]=dC[:,1,0]=fp
        tr=3+f*f;exact=dC/tr[:,None,None]-C*(2*f*fp/tr**2)[:,None,None]
        Gex=np.zeros_like(G);Gex[...,1]=exact
        row["shear_exact_max_error"]=float(np.max(abs(G-Gex)))
        assert row["shear_exact_max_error"]<5e-4 and np.max(abs(press))<1e-8
        def exact_W(tt):
            hh=-np.expm1(-nu*tt)/nu
            f=hh*np.cos(y);fp=-hh*np.sin(y)
            C=np.tile(np.eye(3),(N,1,1));C[:,0,0]+=f*f;C[:,0,1]=C[:,1,0]=f
            dC=np.zeros_like(C);dC[:,0,0]=2*f*fp;dC[:,0,1]=dC[:,1,0]=fp
            tr=3+f*f
            g=dC/tr[:,None,None]-C*(2*f*fp/tr**2)[:,None,None]
            return np.sum(g*g,axis=(1,2))
        step=1e-4
        fd=(exact_W(t+step)-2*exact_W(t)+exact_W(t-step))/step**2
        row["shear_acc_error"]=float(np.max(abs(acc_total-fd)))
        assert row["shear_acc_error"]<5e-4,(t,row["shear_acc_error"])
    assert np.isfinite(G).all() and maxdet<1e-3
    np.savez_compressed(out/("direct_%04d.npz"%round(t*100)),G=G,Gfd=Gfd,W=W,Wfd=Wfd,rateparts=rateparts,pressure=press,acc_parts=acc,acc_total=acc_total,F=F[0],pos=pos[0],D=D)
    print(json.dumps(row,allow_nan=False),flush=True);return row
x=2*np.pi*np.arange(n)/n;u=np.zeros((3,n,n,n))
if family=="shear":u[0]=np.sin(x)[None,:,None]
else:
    u[0]=-1.2*np.sin(x)[None,None,:];u[1]=-4*np.sin(x)[:,None,None];u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
a=proj(ft(u));rows=[];steps=round(T/dt);stride=round(.05/dt)
for j in range(steps+1):
    if j%stride==0 or j==steps:
        rows.append(diagnostics(a,pos,F,G,j*dt));(out/"trace.json").write_text(json.dumps(rows,indent=2))
    if j==steps:break
    z=(a,pos,F,G)
    def add(z,r,h):return tuple(x+h*y for x,y in zip(z,r))
    r1=rhs(*z);r2=rhs(*add(z,r1,dt/2));r3=rhs(*add(z,r2,dt/2));r4=rhs(*add(z,r3,dt))
    a,pos,F,G=tuple(x+dt*(a1+2*a2+2*a3+a4)/6 for x,a1,a2,a3,a4 in zip(z,r1,r2,r3,r4))
    a=proj(a);pos%=2*np.pi
print("Direct gradient transport complete; compare independent finite-difference and resolution diagnostics before inference")
