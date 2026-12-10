import os,json
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
n=int(os.environ["N"]); m=int(os.environ["M"]); nu=float(os.environ["NU"]); dt=float(os.environ["DT"]); family=os.environ["FAMILY"]
out=Path("evidence");out.mkdir(exist_ok=True)
k=fft.fftfreq(n,1/n); K=np.array(np.meshgrid(k,k,fft.rfftfreq(n,1/n),indexing="ij")); q=(K*K).sum(0); safe=np.where(q>0,q,1); mask=np.all(abs(K)<n/3,axis=0)
def ft(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)
def ir(x):return fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),workers=2)
def project(a):return (a-K*(K*a).sum(0)/safe)*mask
def grad(a):return np.stack([ir(1j*K[j]*a) for j in range(3)],axis=0)
def rhs(a):
    u=ir(a); A=grad(a)
    return -project(ft(np.einsum("j...,ji...->i...",u,A)))-nu*q*a
def interp(a,pos):
    u=ir(a); A=grad(a); coords=(pos%(2*np.pi)).T*n/(2*np.pi)
    def ip(v):return map_coordinates(v,coords,order=3,mode="grid-wrap")
    v=np.stack([ip(z) for z in u],1)
    G=np.stack([ip(z) for z in A.reshape(9,n,n,n)],1).reshape(-1,3,3).transpose(0,2,1)
    return v,G
def state(a,pos,F):
    v,G=interp(a,pos)
    return rhs(a),v,G@F
def metrics(a,pos,F,t):
    _,A=interp(a,pos); S=(A+A.transpose(0,2,1))/2
    D=2*nu*np.sum(S*S,axis=(1,2))
    U,s,V=np.linalg.svd(F); C=F@F.transpose(0,2,1)
    Q=C/np.trace(C,axis1=1,axis2=2)[:,None,None]-np.eye(3)/3
    P=U[:,:,0,None]*U[:,None,:,0]; gap=(s[:,0]**2-s[:,1]**2)/np.sum(s*s,axis=1)
    inv=np.linalg.inv(F); spacing=2*np.pi/m
    # Chain rule from the original uniform material lattice to physical coordinates.
    def gradient(T):
        T=T.reshape(m,m,m,3,3)
        da=np.stack([(np.roll(T,-1,j)-np.roll(T,1,j))/(2*spacing) for j in range(3)],axis=-1).reshape(-1,3,3,3)
        dx=np.einsum("nija,nak->nijk",da,inv)
        return np.sum(dx*dx,axis=(1,2,3))
    W=gradient(Q); Wp=gradient(P)
    valid=gap>.1
    v=valid.reshape(m,m,m)
    for j in range(3):valid=valid & np.roll(v,1,j).ravel() & np.roll(v,-1,j).ravel()
    top=W>=np.quantile(W,.9)
    def corr(x,y):
        return float(np.corrcoef(x,y)[0,1]) if len(x)>1 and np.std(x)>1e-14 and np.std(y)>1e-14 else None
    rw=np.ones(n//2+1);rw[1:-1]=2
    tail=float(np.sum(abs(a)**2*q*q*(q>=(n/4)**2)*rw)/max(np.sum(abs(a)**2*q*q*rw),1e-30))
    # Nearest material-neighbor projector mismatch, not a physical Eulerian domain boundary.
    PP=P.reshape(m,m,m,3,3)
    mismatch=np.stack([np.sum((PP-np.roll(PP,-1,j,axis=j))**2,axis=(3,4)) for j in range(3)])
    row=dict(t=t,meanD=float(D.mean()),meanW=float(W.mean()),corr=corr(W,D),top10_share=float(D[top].sum()/max(D.sum(),1e-30)),top10_fraction=float(top.mean()),valid_fraction=float(valid.mean()),director_corr=corr(Wp[valid],D[valid]),maxdet=float(np.max(abs(np.linalg.det(F)-1))),Qtail=tail,mean_material_mismatch=float(mismatch.mean()),maxR=float(np.max((s[:,0]/s[:,-1])**2)))
    assert np.isfinite(W).all() and np.isfinite(D).all()
    np.savez_compressed(out/("snapshot_%04d.npz"%round(t*100)),D=D,W=W,Wp=Wp,gap=gap,valid=valid,pos=pos,F=F,S=S)
    print(json.dumps(row),flush=True);return row
# Exact viscous shear: at y=pi/2 strain vanishes, but the spatial gradient of Q does not.
# F=I+h cos(y)e_x e_y^T; at cos(y)=0, d_y Q= -h(e_x e_y^T+e_y e_x^T)/3.
h=-np.expm1(-nu*.5)/nu
control=dict(t=.5,D=0.,gradQ_squared=2*h*h/9)
assert control["gradQ_squared"]>0
(out/"shear_negative_control.json").write_text(json.dumps(control))
x=2*np.pi*np.arange(n)/n
u=np.zeros((3,n,n,n))
if family=="shear":u[0]=np.sin(x)[None,:,None]
else:
    u[0]=-1.2*np.sin(x)[None,None,:];u[1]=-4*np.sin(x)[:,None,None];u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
    if family=="perturbed":
        u[0]+=.3*np.cos(x)[None,:,None]*np.sin(x)[None,None,:]
        u[1]+=.2*np.sin(2*x)[:,None,None]*np.cos(x)[None,None,:]
a=project(ft(u)); grid=2*np.pi*np.arange(m)/m
pos=np.stack(np.meshgrid(grid,grid,grid,indexing="ij"),-1).reshape(-1,3);F=np.tile(np.eye(3),(len(pos),1,1))
T=.6; stride=round(.05/dt);rows=[]
for j in range(round(T/dt)+1):
    if j%stride==0:
        rows.append(metrics(a,pos,F,j*dt));(out/"trace.json").write_text(json.dumps(rows,indent=2))
    if j==round(T/dt):break
    k1,p1,f1=state(a,pos,F)
    k2,p2,f2=state(a+dt*k1/2,pos+dt*p1/2,F+dt*f1/2)
    k3,p3,f3=state(a+dt*k2/2,pos+dt*p2/2,F+dt*f2/2)
    k4,p4,f4=state(a+dt*k3,pos+dt*p3,F+dt*f3)
    a=project(a+dt*(k1+2*k2+2*k3+k4)/6);pos=(pos+dt*(p1+2*p2+2*p3+p4)/6)%(2*np.pi);F+=dt*(f1+2*f2+2*f3+f4)/6
assert max(r["maxdet"] for r in rows)<1e-3
print("domain diagnostics complete; correlations not a PDE bound",flush=True)
