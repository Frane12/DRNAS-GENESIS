"""Full retained periodic NS plus two Duhamel iterates; floating diagnostics only."""
import argparse,json,math
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser()
p.add_argument("--seed",type=int,required=True);p.add_argument("--n",type=int,required=True)
p.add_argument("--steps",type=int,required=True);p.add_argument("--nu",type=float,required=True);p.add_argument("--amp",type=float,required=True)
a=p.parse_args(); n=a.n; T=.25; dt=T/a.steps; nu=a.nu
def grid(N):
    k=np.fft.fftfreq(N)*N
    K=np.array(np.meshgrid(k,k,k,indexing="ij"))
    k2=np.sum(K*K,axis=0); safe=np.where(k2>0,k2,1.)
    mask=np.max(np.abs(K),axis=0)*3<N
    return K,k2,safe,mask
K,k2,safe,mask=grid(n)
axes=(-3,-2,-1)
def FFT(x): return np.fft.fftn(x,axes=axes,norm="forward")
def IFFT(x): return np.fft.ifftn(x,axes=axes,norm="forward").real
def project(U,K,safe): return U-K*(np.sum(K*U,axis=0)/safe)
def cross(A,B): return np.cross(A,B,axisa=0,axisb=0,axisc=0)
def N(U,K=K,safe=safe,cut=mask):
    W=1j*cross(K,U)
    out=project(FFT(cross(IFFT(U),IFFT(W))),K,safe)
    if cut is not None: out*=cut
    return out
def norms(U,K2=k2):
    a2=np.sum(np.abs(U)**2,axis=0)
    return [float(np.sqrt(np.sum(a2))),float(np.sqrt(np.sum(K2*a2)))]
def strain(U):
    grad=np.stack([IFFT(1j*K[j]*U) for j in range(3)],axis=1)
    return (grad+grad.swapaxes(0,1))/2
def work(S):
    B=np.moveaxis(S,(0,1),(-2,-1))
    return float(-4*np.mean(np.linalg.det(B))),float(np.mean(np.sum(S*S,axis=(0,1))**1.5)**(1/3))
rng=np.random.default_rng(a.seed)
U=np.zeros((3,n,n,n),complex)
# Frozen independent 3D geometries, same modes across refinements.
modes=[(1,1,0),(0,1,2),(2,0,1),(1,-2,2),(3,1,-1),(2,2,1)]
if a.seed==382: modes=[(1,0,1),(2,1,0),(-1,2,1),(0,2,3),(3,-1,2),(1,3,-2),(2,-2,3)]
for mode in modes:
    k=np.array(mode); z=rng.normal(size=3)+1j*rng.normal(size=3); z-=k*np.dot(k,z)/np.dot(k,k)
    U[:,tuple(i%n for i in mode)[0],mode[1]%n,mode[2]%n]=z
    U[:,(-mode[0])%n,(-mode[1])%n,(-mode[2])%n]=z.conjugate()
U=project(U,K,safe)*mask
U*=a.amp/norms(U)[0]; U0=U.copy()
B=np.zeros_like(U); C=np.zeros_like(U)
def heat(t): return U0*np.exp(-nu*k2*t)
def rhs(t,U,B,C):
    A=heat(t); V=A+B; na=N(A); nv=N(V)
    return (-nu*k2*U+N(U),-nu*k2*B+na,-nu*k2*C+nv-na)
def sample(t,U,B,C):
    A=heat(t); V=A+B; W=V+C
    e=U-V; q=U-W
    pe,me=work(strain(e)); pa,ma=work(strain(C)); pq,mq=work(strain(q))
    work_op=float(np.sum((k2*np.conj(e)*N(e)).real))
    upper=pa+4/(3*np.sqrt(6))*(3*ma*ma*mq+3*ma*mq*mq+mq**3)
    return {"t":t,"heat":norms(U-A),"picard1":norms(e),"picard2":norms(q),"energy":norms(U)[0]**2/2,
            "P_e":pe,"P_center":pa,"M":ma,"epsilon":mq,"signed_upper_sample":float(upper),
            "betchov_defect":abs(pe-work_op),"divergence":float(np.max(np.abs(np.sum(K*U,axis=0))))}
rows=[sample(0,U,B,C)]
for i in range(a.steps):
    t=i*dt; state=(U,B,C); k1=rhs(t,*state)
    k2r=rhs(t+dt/2,*(x+dt*y/2 for x,y in zip(state,k1)))
    k3r=rhs(t+dt/2,*(x+dt*y/2 for x,y in zip(state,k2r)))
    k4=rhs(t+dt,*(x+dt*y for x,y in zip(state,k3r)))
    U,B,C=(x+dt*(j+2*k+2*l+m)/6 for x,j,k,l,m in zip(state,k1,k2r,k3r,k4))
    if (i+1)%max(1,a.steps//10)==0 or i+1==a.steps: rows.append(sample((i+1)*dt,U,B,C))
    assert np.isfinite(U).all() and np.isfinite(B).all() and np.isfinite(C).all()
A=heat(T); V=A+B; W=V+C
# Independent advection at the retained endpoint
ur=IFFT(U); adv=np.zeros_like(ur)
for j in range(3): adv+=ur[j]*IFFT(1j*K[j]*U)
alt=project(-FFT(adv),K,safe)*mask
operator_defect=norms(N(U)-alt)[0]
# Padded all quadratic outputs of the retained reference, no output cutoff
def pad(U):
    out=np.zeros((3,2*n,2*n,2*n),complex)
    idx=(np.fft.fftfreq(n)*n).astype(int)%(2*n)
    out[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]=U
    return out
KP,k2P,safeP,_=grid(2*n); VP,CP,WP=pad(V),pad(C),pad(W)
# N(a,b) bilinear via independent projected rotation is not valid for distinct fields;
# use advective form for each mixed term.
def bil(U,V):
    u=IFFT(U); result=np.zeros_like(u)
    for j in range(3): result-=u[j]*IFFT(1j*KP[j]*V)
    return project(FFT(result),KP,safeP)
res=N(VP,KP,safeP,None)-N(WP,KP,safeP,None)
mixed=-bil(VP,CP)-bil(CP,VP)-bil(CP,CP)
res_defect=norms(res-mixed,k2P)[0]
r={"scope":"floating periodic Galerkin controls, no continuous R3 certificate","seed":a.seed,"N":n,"steps":a.steps,"nu":nu,"amplitude_rms":a.amp,"T":T,"samples":rows,
"operator_defect":operator_defect,"full_quadratic_residual_defect":res_defect,"full_picard2_residual":norms(res,k2P)}
assert operator_defect<1e-8 and res_defect<1e-8
assert max(x["divergence"] for x in rows)<1e-8
assert max(x["betchov_defect"] for x in rows)<1e-7
assert all(x["P_e"]<=x["signed_upper_sample"]+1e-8 for x in rows)
Path("cross_dual38_dns.json").write_text(json.dumps(r,indent=2))
np.savez_compressed("cross_dual38_fields.npz",u0=U0,u=U,a=A,b=B,c=C)
print(json.dumps({k:v for k,v in r.items() if k!="samples"}),flush=True);print("final",rows[-1],flush=True)
