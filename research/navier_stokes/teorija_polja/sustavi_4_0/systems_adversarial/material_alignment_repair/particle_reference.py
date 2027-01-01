"""Independent Lagrangian quadrature of the same initial smooth receiver.
RK4 full velocity and particle trajectories, periodic cubic/quintic interpolation.
All particles carry immutable initial receiver weights. No advected Eulerian mask.
"""
import argparse,json,os,time
os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
from scipy.special import expit
def run(N,dt,nu,eps,tau,order,J,T,out):
    N=np.array(N);Q=3*N//2;lens=np.sqrt([3.,2.,6.]);V=(2*np.pi)**3/np.prod(lens)
    K=(N-1)//3;ns=[np.rint(fft.fftfreq(n)*n).astype(int) for n in N]
    kn=np.array(np.meshgrid(*ns,indexing="ij"));k=kn*lens[:,None,None,None];k2=np.sum(k*k,0)
    inv=np.divide(1.,k2,out=np.zeros_like(k2),where=k2>0);mask=np.all(abs(kn)<=K[:,None,None,None],axis=0)
    def I(x):return fft.ifftn(x,axes=(-3,-2,-1),workers=1).real*np.prod(N)
    def F(x):return fft.fftn(x,axes=(-3,-2,-1),workers=1)/np.prod(N)
    def proj(x):return (x-k*np.sum(k*x,0)*inv)*mask
    def rhs(u):return proj(F(np.cross(I(u),I(1j*np.cross(k,u,axis=0)),axis=0)))-nu*k2*u
    X,Y,Z=np.meshgrid(*[2*np.pi*np.arange(n)/n for n in N],indexing="ij")
    u=proj(F(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X)])))
    def en(u):return V*np.sum(abs(1j*np.cross(k,u,axis=0))**2)/2
    R0=en(u)
    nn=[np.rint(fft.fftfreq(n)*n).astype(int) for n in Q]
    pkn=np.array(np.meshgrid(*nn,indexing="ij"));pk=pkn*lens[:,None,None,None];pk2=np.sum(pk*pk,0);pinv=np.divide(1.,pk2,out=np.zeros_like(pk2),where=pk2>0)
    KL=(Q-1)//3;maskL=np.all(abs(pkn)<=KL[:,None,None,None],axis=0)
    ox=[np.where(abs(n)<=K[i])[0] for i,n in enumerate(ns)];px=[ns[i][ox[i]]%Q[i] for i in range(3)]
    def up(x):
        b=np.zeros(x.shape[:-3]+tuple(Q),complex)
        b[...,px[0][:,None,None],px[1][None,:,None],px[2][None,None,:]]=x[...,ox[0][:,None,None],ox[1][None,:,None],ox[2][None,None,:]]
        return b
    def qi(x):return fft.ifftn(x,axes=(-3,-2,-1),workers=1).real*np.prod(Q)
    def qf(x):return fft.fftn(x,axes=(-3,-2,-1),workers=1)/np.prod(Q)
    def grad(U):return np.moveaxis(qi(1j*pk[None,:]*U[:,None]),(0,1),(-2,-1))
    fd=lambda x,y:np.einsum("...ij,...ij->...",x,y)
    dot=lambda x,y:np.einsum("...i,...i->...",x,y)
    mv=lambda x,y:np.einsum("...ij,...j->...i",x,y)
    sym=lambda x:(x+x.swapaxes(-1,-2))*.5
    curl=lambda x:np.stack([x[...,2,1]-x[...,1,2],x[...,0,2]-x[...,2,0],x[...,1,0]-x[...,0,1]],axis=-1)
    def interp(arr,pos):
        arr=np.asarray(arr)
        return np.array([map_coordinates(x,pos,order=order,mode="grid-wrap",prefilter=True) for x in arr])
    def vn(u,pos):
        return interp(qi(up(u)),pos)*(lens*Q/(2*np.pi))[:,None]
    def get(u,du,pos,W):
        U=up(u);Ut=up(du);A=grad(U);At=grad(Ut);S=sym(A);w=curl(A);Sw=mv(S,w);m=dot(w,w);P=dot(w,Sw)
        eig,E=np.linalg.eigh(S);a=eig[...,-1];ev=np.exp((eig-a[...,None])/tau);den=ev.sum(-1);r=ev/den[...,None];f=a+tau*np.log(den);rho=(E*r[...,None,:])@E.swapaxes(-1,-2)
        B=m*f;B0=m*a
        if W is None:
            rms=np.sqrt(np.mean(P*P)+1e-24);W=expit(qi(qf(2.5*(P/rms-.75))*maskL)).ravel()
        def wm(arr):return V*np.mean(interp(arr,pos)*W[None,:],axis=-1)
        PB=wm(np.stack([P,B,B0]));eta=PB[0]/PB[1]
        q=np.trace(A@A,axis1=-2,axis2=-1);ph=qf(q)*pinv;H=np.moveaxis(qi(-pk[:,None]*pk[None,:]*ph),(0,1),(-2,-1));trH=np.trace(H,axis1=-2,axis2=-1);Hdev=H-trH[...,None,None]*np.eye(3)/3
        v=np.moveaxis(qi(U),0,-1)
        er=Ut+qf(np.moveaxis(mv(A,v),-1,0))+1j*pk*ph+nu*pk2*U
        EA=grad(er)
        def PBder(G):
            wG=curl(G);sG=sym(G)
            return np.stack([2*dot(wG,Sw)+dot(w,mv(sG,w)),2*dot(wG,w)*f+m*fd(rho,sG)])
        geo=wm(PBder(-A@A));dev=wm(PBder(-Hdev));iso=wm(PBder(-(H-Hdev)));vis=wm(PBder(nu*grad(-pk2*U)));err=wm(PBder(EA))
        parts=np.stack([geo,dev,iso,vis,err]);ratio=(parts[:,0]-eta*parts[:,1])/PB[1]
        directrepair=(parts[:,0]-parts[:,1])/PB[1]
        capacityeffect=(1-eta)*parts[:,1]/PB[1]
        return dict(PB=PB.tolist(),eta=float(eta),eta_exact=float(PB[0]/PB[2]),parts=parts.tolist(),ratio_parts=ratio.tolist(),direct_repair_ratio=directrepair.tolist(),capacity_ratio=capacityeffect.tolist()),W
    du=rhs(u);pos=None;W=None;j=0;rows=[];prev=None;start=time.time();rec0=None;last_t=0.
    ints=np.zeros((5,2));rats=np.zeros(5);repair=np.zeros(5);capacity=np.zeros(5)
    for i in range(1,round(T/dt)+1):
        a=du;u2=u+dt*a/2;b=rhs(u2);u3=u+dt*b/2;c=rhs(u3);u4=u+dt*c;d=rhs(u4)
        if pos is not None:
            k1=vn(u,pos);k2p=vn(u2,pos+dt*k1/2);k3=vn(u3,pos+dt*k2p/2);k4=vn(u4,pos+dt*k3)
            pos=(pos+dt*(k1+2*k2p+2*k3+k4)/6)%Q[:,None]
        u=proj(u+dt*(a+2*b+2*c+d)/6);du=rhs(u);zz=en(u);t=i*dt
        if pos is None:
            if zz<R0*2:continue
            pos=np.indices(tuple(Q),dtype=float).reshape(3,-1);prev,W=get(u,du,pos,None);rec0=prev;last_t=t;j=1
            print("initial",t,zz/R0,prev["eta"],flush=True);continue
        cur,_=get(u,du,pos,W)
        for k0,arr in [("parts",ints),("ratio_parts",rats),("direct_repair_ratio",repair),("capacity_ratio",capacity)]:
            arr+=dt*(np.array(prev[k0])+np.array(cur[k0]))/2
        prev=cur
        if zz>=R0*2**(j+1) or i==round(T/dt):
            complete=bool(zz>=R0*2**(j+1));row=dict(record=j+1,complete=complete,t0=last_t,t=t,Z_ratio=zz/R0,start=rec0,end=cur,eta_change=cur["eta"]-rec0["eta"],integrated_ratio_channels=rats.tolist(),integrated_PB_channels=ints.tolist(),direct_repair_ratio=repair.tolist(),capacity_ratio=capacity.tolist(),ratio_closure=float(cur["eta"]-rec0["eta"]-rats.sum()),PB_closure=(np.array(cur["PB"][:2])-np.array(rec0["PB"][:2])-ints.sum(0)).tolist())
            rows.append(row);print("record",j+1,"t",t,"eta",cur["eta"],"closure",row["ratio_closure"],"seconds",time.time()-start,flush=True)
            data=dict(N=N.tolist(),Q=Q.tolist(),dt=dt,nu=nu,eps=eps,tau=tau,order=order,initial_weight_volume=float(V*np.mean(W)),columns=["geometry","pressure_dev","pressure_iso","full_viscous_material_derivative","velocity_projection_residual"],rows=rows)
            open(out,"w").write(json.dumps(data,indent=2))
            if not complete or j+1>=J:break
            j+=1;rec0=cur;last_t=t;ints*=0;rats*=0;repair*=0;capacity*=0
    return data
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--N",nargs=3,type=int,default=[12,96,12]);p.add_argument("--dt",type=float,default=.02);p.add_argument("--nu",type=float,default=1e-5);p.add_argument("--eps",type=float,default=.15);p.add_argument("--tau",type=float,default=.15);p.add_argument("--order",type=int,default=3);p.add_argument("--J",type=int,default=3);p.add_argument("--T",type=float,default=4.);p.add_argument("--out",required=True);a=p.parse_args();run(a.N,a.dt,a.nu,a.eps,a.tau,a.order,a.J,a.T,a.out)
