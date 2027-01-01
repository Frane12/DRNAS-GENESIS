"""Full oblique periodic 3DNS: Betchov geometry deficits and weighted flux balance.
Numerical Galerkin replay, not an R3 certificate. No separate dissipation reserve.
"""
import argparse,json,os
os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
from scipy import fft
from itertools import product
from time import time
C=2/(3*np.sqrt(6.)); a=1/np.sqrt(6.); chi=6/25; c0=99/100; d0=33/200
def run(N,dt,nu,eps,J,T,out):
    N=np.array(N);Q=(3*N//2);lens=np.sqrt([3.,2.,6.]);V=(2*np.pi)**3/np.prod(lens)
    K=(N-1)//3
    ns=[np.rint(fft.fftfreq(n)*n).astype(int) for n in N]
    kn=np.array(np.meshgrid(*ns,indexing="ij")); k=kn*lens[:,None,None,None]; k2=np.sum(k*k,0)
    inv=np.divide(1.,k2,out=np.zeros_like(k2),where=k2>0);mask=np.all(abs(kn)<=K[:,None,None,None],axis=0)
    def I(x):return fft.ifftn(x,axes=(-3,-2,-1),workers=1).real*np.prod(N)
    def F(x):return fft.fftn(x,axes=(-3,-2,-1),workers=1)/np.prod(N)
    def proj(x):return (x-k*np.sum(k*x,0)*inv)*mask
    def rhs(u):return proj(F(np.cross(I(u),I(1j*np.cross(k,u,axis=0)),axis=0)))-nu*k2*u
    X,Y,Z=np.meshgrid(*[2*np.pi*np.arange(n)/n for n in N],indexing="ij")
    u=proj(F(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X)])))
    def en(u):return V*np.sum(abs(1j*np.cross(k,u,axis=0))**2)/2
    def energy(u):return V*np.sum(abs(u)**2)/2
    R0=en(u)
    nn=[np.rint(fft.fftfreq(n)*n).astype(int) for n in Q]
    pk=np.array(np.meshgrid(*nn,indexing="ij"))*lens[:,None,None,None];pk2=np.sum(pk*pk,0);pinv=np.divide(1.,pk2,out=np.zeros_like(pk2),where=pk2>0)
    ox=[np.where(abs(n)<=K[i])[0] for i,n in enumerate(ns)];px=[ns[i][ox[i]]%Q[i] for i in range(3)]
    def up(x):
        b=np.zeros(x.shape[:-3]+tuple(Q),complex)
        b[...,px[0][:,None,None],px[1][None,:,None],px[2][None,None,:]]=x[...,ox[0][:,None,None],ox[1][None,:,None],ox[2][None,None,:]]
        return b
    def qi(x):return fft.ifftn(x,axes=(-3,-2,-1),workers=1).real*np.prod(Q)
    def qf(x):return fft.fftn(x,axes=(-3,-2,-1),workers=1)/np.prod(Q)
    def grad(U):
        return np.moveaxis(qi(1j*pk[None,:]*U[:,None]),(0,1),(-2,-1))
    fd=lambda x,y:np.einsum("...ij,...ij->...",x,y)
    dot=lambda x,y:np.einsum("...i,...i->...",x,y)
    mv=lambda x,y:np.einsum("...ij,...j->...i",x,y)
    integ=lambda x:V*np.mean(x,axis=tuple(range(x.ndim-3,x.ndim))) # spatial axes last only
    def mean(x):return V*float(np.mean(x))
    phase=np.array(np.meshgrid(*[2*np.pi*np.arange(n)/n for n in Q],indexing="ij"))
    masks=[];gws=[];lws=[]
    for signs in product([-1,1],repeat=3):
        s=np.array(signs)[:,None,None,None]
        f=(1+s*np.cos(phase))/2;g=-s*np.sin(phase)*lens[:,None,None,None]/2;dd=-s*np.cos(phase)*lens[:,None,None,None]**2/2
        W=np.prod(f,0);gW=np.stack([g[i]*f[(i+1)%3]*f[(i+2)%3] for i in range(3)],axis=-1);lW=sum(dd[i]*f[(i+1)%3]*f[(i+2)%3] for i in range(3))
        masks.append(W);gws.append(gW);lws.append(lW)
    W=np.array(masks);GW=np.array(gws);LW=np.array(lws)
    errmax={}
    def track(name,x,scale):
        val=float(np.max(abs(x))/max(float(scale),1e-300));errmax[name]=max(errmax.get(name,0.),val)
    def get(u,du):
        U=up(u);Ut=up(du);v=np.moveaxis(qi(U),0,-1);A=grad(U);At=grad(Ut)
        S=(A+A.swapaxes(-1,-2))*.5
        w=np.stack([A[...,2,1]-A[...,1,2],A[...,0,2]-A[...,2,0],A[...,1,0]-A[...,0,1]],axis=-1)
        m=dot(w,w);P=dot(w,mv(S,w));r2=fd(A,A);r=np.sqrt(r2);lam=np.linalg.eigvalsh(S)[...,-1]
        A2=A@A;q=np.trace(A2,axis1=-2,axis2=-1);tr3=np.trace(A2@A,axis1=-2,axis2=-1)
        cap=C*r2*r;shape=2*(lam-a*r)**2*(lam+2*a*r);align=.5*(lam*m-P)
        scale=max(np.max(cap),1e-300);track("pointwise_cubic",P-(cap-shape-align+2*tr3/3),scale)
        track("negative_deficit",np.minimum(shape,0)+np.minimum(align,0),scale)
        track("betchov_null",mean(tr3),mean(cap))
        poly=np.einsum("...ij,...ji->...",A,A2);track("trace3",poly-tr3,scale)
        ph=qf(q)*pinv;gp=np.moveaxis(qi(1j*pk*ph),0,-1)
        H=np.moveaxis(qi(-pk[:,None]*pk[None,:]*ph),(0,1),(-2,-1))
        track("poisson",np.trace(H,axis1=-2,axis2=-1)+q,max(np.max(abs(q)),1e-300))
        er=Ut+qf(np.moveaxis(mv(A,v),-1,0))+1j*pk*ph+nu*pk2*U
        EA=grad(er)
        adv=np.zeros_like(A); gradcost=np.zeros_like(r2)
        for i in range(3):
            B=grad(1j*pk[i]*U);adv+=B*v[...,i,None,None];gradcost+=fd(B,B)
        lapA=grad(-pk2*U)
        track("full_gradient_PDE",At+adv-nu*lapA+A2+H-EA,max(np.max(abs(At))+np.max(abs(adv)),1e-300))
        # trace(A)=0, adj(A)=A^2-q I/2; exact Piola flux. Pressure gradient gauge arbitrary.
        adj=A2-q[...,None,None]*np.eye(3)/2
        geomflux=mv(adj,v)/3
        presflux=mv(A,gp)
        dW=lambda x:V*np.mean(W*x,axis=(1,2,3))
        fW=lambda X:V*np.mean(dot(GW,X),axis=(1,2,3))
        g=fW(geomflux);p=fW(presflux)
        transport=V*np.mean(dot(GW,v)*r2/2,axis=(1,2,3))
        diffusion=V*np.mean(LW*nu*r2/2,axis=(1,2,3))
        c=dW(cap);ss=dW(shape);aa=dW(align);vis=dW(nu*gradcost);res=dW(fd(A,EA));der=dW(fd(A,At));z=dW(r2/2)
        terms=np.stack([c,-ss,-aa,g,p,transport,diffusion,-vis,res],axis=-1)
        track("zone_balance",der-terms.sum(-1),max(np.max(abs(der)),np.max(abs(terms))))
        track("partition_flux_zero",np.array([g.sum(),p.sum(),transport.sum(),diffusion.sum()]),max(np.max(abs(terms)),1e-300))
        track("zone_betchov_flux",dW(tr3)+3*g,max(np.max(abs(terms)),1e-300))
        M=float(r.max()); Dm=chi*M*r2-P+c0*tr3+d0*M*q
        track("negative_joint_clock_defect",np.minimum(Dm,0),max(chi*M**3,1e-300))
        jointflux=(1-c0)*mv(adj,v)+mv(A,gp-d0*M*v)
        terms2=np.stack([dW(chi*M*r2),-dW(Dm),fW(jointflux),transport,diffusion,-vis,res],axis=-1)
        track("joint_clock_zone_balance",der-terms2.sum(-1),max(np.max(abs(der)),np.max(abs(terms2))))
        track("joint_flux_partition",terms2[:,2].sum(),max(np.max(abs(terms2)),1e-300))
        zz=en(u);D=mean(gradcost);Ptot=mean(P);zdot=V*np.real(np.sum(np.conj(1j*np.cross(k,u,axis=0))*(1j*np.cross(k,du,axis=0))))
        track("global_enstrophy",zdot-Ptot+nu*D,max(abs(Ptot),nu*D,1e-300))
        track("gradient_storage",z.sum()-zz,zz)
        # Exact normalized global identity: d log Z = ideal - shape - alignment - viscosity.
        vals=np.array([mean(cap),mean(shape),mean(align),nu*D,Ptot,2*C*M*zz,2*chi*M*zz,mean(Dm)])/zz
        # Energy-weighted maximum deficit is nonnegative, ratio bounded by 1.
        assert vals[5]>=vals[0]-1e-10
        return vals,terms,terms2,zz,energy(u),z,zdot
    du=rhs(u);vv,tt,tt2,zz,e,z,zd=get(u,du);initial=zz;zfirst=z.copy();start=time();rows=[]
    vtot=np.zeros(8);ztot=np.zeros((8,9));ztot2=np.zeros((8,7));j=0;record_time=0.;last_report=-1
    for i in range(1,round(T/dt)+1):
        a1=du;b=rhs(u+dt*a1/2);c=rhs(u+dt*b/2);d=rhs(u+dt*c)
        un=proj(u+dt*(a1+2*b+2*c+d)/6);dun=rhs(un)
        vn,tn,tn2,zn,enew,znew,zdn=get(un,dun)
        vtot+=dt*(vv+vn)/2;ztot+=dt*(tt+tn)/2;ztot2+=dt*(tt2+tn2)/2
        u,du,vv,tt,tt2,zz,e,z,zd=un,dun,vn,tn,tn2,zn,enew,znew,zdn
        t=i*dt
        if zz>=R0*2**(j+1) or i==round(T/dt):
            complete=bool(zz>=R0*2**(j+1));log=float(np.log(zz/initial));rec=dict(record=j+1,complete=complete,t0=record_time,t=t,Z_ratio=zz/R0,log_increment=log,ideal=float(vtot[0]),shape=float(vtot[1]),align=float(vtot[2]),visc=float(vtot[3]),signed_production=float(vtot[4]),max_clock=float(vtot[5]),defect_fraction=float((vtot[1]+vtot[2])/vtot[0]),log_closure=float(vtot[0]-vtot[1]-vtot[2]-vtot[3]-log),zone_columns=["ideal","minus_shape","minus_alignment","cofactor_flux","pressure_flux","adv_flux","diff_flux","minus_visc","galerkin_residual"],zone_terms=ztot.tolist(),zone_delta=(z-zfirst).tolist(),zone_time_residual=(z-zfirst-ztot.sum(-1)).tolist(),joint_clock=float(vtot[6]),joint_deficit=float(vtot[7]),joint_log_closure=float(vtot[6]-vtot[7]-vtot[3]-log),joint_zone_columns=["joint_clock","minus_joint_deficit","joint_flux","adv_flux","diff_flux","minus_visc","galerkin_residual"],joint_zone_terms=ztot2.tolist(),joint_zone_time_residual=(z-zfirst-ztot2.sum(-1)).tolist(),energy=e)
            rows.append(rec);print("N",N.tolist(),"dt",dt,"record",j+1,"complete",complete,"t",t,"ratio",zz/R0,"defect_fraction",rec["defect_fraction"],"ideal",rec["ideal"],"log",log,"close",rec["log_closure"],"seconds",time()-start,flush=True)
            data=dict(N=N.tolist(),Q=Q.tolist(),dt=dt,nu=nu,eps=eps,R0=R0,rows=rows,max_relative_identity_errors=errmax)
            open(out,"w").write(json.dumps(data,indent=2))
            if not complete or j+1>=J:break
            j+=1;record_time=t;initial=zz;zfirst=z.copy();vtot*=0;ztot*=0;ztot2*=0
    return data
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--N",nargs=3,type=int,default=[12,96,12]);p.add_argument("--dt",type=float,default=.02);p.add_argument("--nu",type=float,default=1e-5);p.add_argument("--eps",type=float,default=.002);p.add_argument("--J",type=int,default=4);p.add_argument("--T",type=float,default=6.);p.add_argument("--out",required=True);a0=p.parse_args();run(a0.N,a0.dt,a0.nu,a0.eps,a0.J,a0.T,a0.out)
