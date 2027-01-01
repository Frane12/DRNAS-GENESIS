"""Full unforced 3D periodic Galerkin evolution in orthonormal oblique coordinates.
Independent positive SSPRK2 response observer, same actual spatial jumps, per-record four-vector and norm.
No artificial forcing or restart. The observer alone is diffusive and not a continuum certificate.
"""
import argparse,json,time,os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft
def run(N,Q,dt,nu,eps,J,T,output):
    lens=np.sqrt([3.,2.,6.]);V=(2*np.pi)**3/np.prod(lens);N=np.array(N);Q=np.array(Q)
    K=(N-1)//3
    ns=[np.rint(fft.fftfreq(n)*n).astype(int) for n in N]
    kn=np.array(np.meshgrid(*ns,indexing='ij'));k=kn*lens[:,None,None,None];k2=np.sum(k*k,0);inv=np.divide(1.,k2,out=np.zeros_like(k2),where=k2>0);mask=np.all(abs(kn)<=K[:,None,None,None],axis=0)
    def I(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=1).real*np.prod(N)
    def F(a):return fft.fftn(a,axes=(-3,-2,-1),workers=1)/np.prod(N)
    def proj(a):return (a-k*np.sum(k*a,0)*inv)*mask
    def rhs(u):return proj(F(np.cross(I(u),I(1j*np.cross(k,u,axis=0)),axis=0)))-nu*k2*u
    X,Y,Z=np.meshgrid(*[2*np.pi*np.arange(n)/n for n in N],indexing='ij')
    u=proj(F(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X)])))
    def z(u):return V*np.sum(abs(1j*np.cross(k,u,axis=0))**2)/2
    def energy(u):return V*np.sum(abs(u)**2)/2
    R0=z(u);l0=(2*R0)**2/nu**3;lam2=l0*l0;E0=energy(u)
    pn=[np.rint(fft.fftfreq(n)*n).astype(int) for n in Q];pk=np.array(np.meshgrid(*pn,indexing='ij'))*lens[:,None,None,None];pk2=np.sum(pk*pk,0);pinv=np.divide(1.,pk2,out=np.zeros_like(pk2),where=pk2>0)
    ox=[np.where(abs(n)<=K[i])[0] for i,n in enumerate(ns)];px=[ns[i][ox[i]]%Q[i] for i in range(3)]
    def up(a):
        b=np.zeros(a.shape[:-3]+tuple(Q),complex);b[...,px[0][:,None,None],px[1][None,:,None],px[2][None,None,:]]=a[...,ox[0][:,None,None],ox[1][None,:,None],ox[2][None,None,:]];return b
    def qi(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=1).real*np.prod(Q)
    def qf(a):return fft.fftn(a,axes=(-3,-2,-1),workers=1)/np.prod(Q)
    def grad(U):
        out=np.empty(tuple(Q)+(3,3))
        for i in range(3):
            for j in range(3):out[...,i,j]=qi(1j*pk[j]*U[i])
        return out
    sym=lambda a:(a+a.swapaxes(-1,-2))*.5
    curl=lambda a:np.stack([a[...,2,1]-a[...,1,2],a[...,0,2]-a[...,2,0],a[...,1,0]-a[...,0,1]],axis=-1)
    dot=lambda a,b:np.einsum('...i,...i->...',a,b);fdot=lambda a,b:np.einsum('...ij,...ij->...',a,b);mv=lambda a,b:np.einsum('...ij,...j->...i',a,b);trprod=lambda a,b:np.einsum('...ij,...ji->...',a,b);c=np.sqrt(2/9)
    def source(u,du,j):
        U=up(u);Ut=up(du);A=grad(U);At=grad(Ut);v=qi(U);vv=np.moveaxis(v,0,-1)
        S=sym(A);w=curl(A);Sw=mv(S,w);P=dot(w,Sw);q=trprod(A,A);r2=fdot(A,A);d=r2/lam2+16.**j
        NV=np.concatenate([P[...,None],c*q[...,None]*w],axis=-1);g=NV/d[...,None]**1.5
        def deriv(B,second=False):
            sb=sym(B);wb=curl(B);Pb=2*dot(wb,Sw)+dot(w,mv(sb,w));qb=2*trprod(A,B);ab=fdot(A,B)/lam2
            Nb=np.concatenate([Pb[...,None],c*(qb[...,None]*w+q[...,None]*wb)],axis=-1)
            gp=Nb/d[...,None]**1.5-3*ab[...,None]*NV/d[...,None]**2.5
            if not second:return gp
            Pbb=2*dot(wb,mv(S,wb))+4*dot(wb,mv(sb,w));qbb=2*trprod(B,B);bb=fdot(B,B)/lam2
            Nbb=np.concatenate([Pbb[...,None],c*(qbb[...,None]*w+2*qb[...,None]*wb)],axis=-1)
            return gp,Nbb/d[...,None]**1.5-6*ab[...,None]*Nb/d[...,None]**2.5+(-3*bb/d**2.5+15*ab*ab/d**3.5)[...,None]*NV
        ph=qf(q)*pinv;H=np.moveaxis(qi(-pk[:,None]*pk[None,:]*ph),(0,1),(-2,-1))
        er=Ut+qf(np.moveaxis(mv(A,vv),-1,0))+1j*pk*ph+nu*pk2*U;EA=grad(er)
        rg=deriv(-A@A)+deriv(-H);re=deriv(EA);vis=np.zeros_like(g);adv=np.zeros_like(A)
        for i in range(3):
            B=grad(1j*pk[i]*U);dg,ddg=deriv(B,True);vis-=nu*ddg;adv+=B*vv[...,i,None,None]
        rg+=vis
        direct=deriv(At+adv-grad(-nu*pk2*U))+vis
        denom=max(float(np.linalg.norm(direct,axis=-1).max()),1e-300)
        metrics=dict(chain_relative=float(np.linalg.norm(direct-rg-re,axis=-1).max()/denom),pressure_hessian_sup=float(np.linalg.norm(H,axis=(-1,-2)).max()),q_sup=float(abs(q).max()),e_sup=float(np.linalg.norm(re,axis=-1).max()),rmax=float(np.sqrt(r2.max())),physical_source_sup=float(np.linalg.norm(rg,axis=-1).max()))
        b=w/np.sqrt(2);jg=np.concatenate([dot(b,g[...,1:])[...,None],-b*g[...,:1]],axis=-1);metrics.update(skew_sup=float(np.linalg.norm(jg,axis=-1).max()),skew_dot=float(abs(dot(g,jg)).max()),rem_sup=float(np.linalg.norm(rg-jg,axis=-1).max()));return np.moveaxis(g,-1,0),np.moveaxis(rg-jg,-1,0),np.moveaxis(re,-1,0),v,r2,metrics,np.moveaxis(b,-1,0)
    dx=2*np.pi/(Q*lens)
    cvis=2*nu*np.sum(1/dx**2)
    def step(p,v,h,S):
        mid=1-h*(np.sum(abs(v)/dx[:,None,None,None],axis=0)+cvis)
        assert np.min(mid)>=-1e-13
        r=p*mid
        for i in range(3):
            r+=np.roll(p,1,axis=i+1)*(h*np.maximum(v[i],0)/dx[i]+h*nu/dx[i]**2)
            r+=np.roll(p,-1,axis=i+1)*(h*np.maximum(-v[i],0)/dx[i]+h*nu/dx[i]**2)
        return r+h*S
    def rotate(p,b,h):
        bn=np.linalg.norm(b,axis=0);n=np.divide(b,bn[None],out=np.zeros_like(b),where=bn[None]>0);c=np.cos(h*bn);s=np.sin(h*bn)
        # 0: passive, 4: Galerkin e, 8+5*i: each physical vector. Norm envelopes not rotated.
        for start in [0,4]+list(range(8,len(p),5)):
            g=p[start:start+4];z=g[0].copy();w=np.sum(n*g[1:],axis=0)
            g[0]=c*z+s*w;g[1:]+=n*((c-1)*w-s*z)
        return p
    def forcing(rg,re,j,nj):
        p=np.zeros((8+5*nj,*Q));p[4:8]=re;p[8+5*j:12+5*j]=rg;p[12+5*j]=np.linalg.norm(rg,axis=0);return p
    def obs(t,zz,u,g,p,j,jump,m,clock):
        B=p[8:].reshape(j+1,5,*Q);W=B[:,:4].sum(0);M=B[:,4].sum(0);wn=np.linalg.norm(W,axis=0);gn=np.linalg.norm(g,axis=0)
        recon=p[:4]+p[4:8]+W
        def recv(ix):
            at=(slice(None),)+ix;vi=B[(slice(None),slice(0,4))+ix];mi=B[(slice(None),4)+ix];total=vi.sum(0);mass=mi.sum();q=total/max(mass,1e-300);xi=np.divide(vi,mi[:,None],out=np.zeros_like(vi),where=mi[:,None]>0);weights=mi/max(mass,1e-300)
            inner=float(np.sum(weights*(1-np.sum(xi*xi,axis=1))));between=float(np.sum(weights*np.sum((xi-q)**2,axis=1)));D=1-float(q@q)
            n=g[at]/max(float(gn[ix]),1e-300)
            return dict(ix=list(map(int,ix)),G=float(gn[ix]),physical=float(np.linalg.norm(total)),absolute=float(mass),coherence=float(np.linalg.norm(q)),loss=D,within=inner,between=between,loss_error=abs(D-inner-between),physical_signed=float(n@total),e_signed=float(n@p[4:8][at]),passive_signed=float(n@p[:4][at]),replay_error=float(np.linalg.norm(g[at]-recon[at])),per_record_vector=vi.tolist(),per_record_absolute=mi.tolist(),per_record_signed=(vi@n).tolist(),per_record_norm=np.linalg.norm(vi,axis=1).tolist())
        ix=np.unravel_index(np.argmax(gn),gn.shape);wx=np.unravel_index(np.argmax(wn),wn.shape)
        result=dict(t=t,Z=zz,E=energy(u),record=j,jump=jump,X=clock,Gmax=float(gn.max()),vector_response_max=float(wn.max()),max_triangle_violation=float(np.maximum(wn-M,0).max()),max_observer_error=float(np.linalg.norm(g-recon,axis=0).max()),receiver=recv(ix),max_response_receiver=recv(wx),**m)
        return result
    j=0;du=rhs(u);g,rg,re,v,r2,m,b0=source(u,du,j);p=np.zeros((13,*Q));p[:4]=g;S0=forcing(rg,re,j,j+1);rows=[];zz=z(u);clock=0.;start=time.time();peak=0.;maxC=0.;maxchain=0.
    for i in range(round(T/dt)):
        a=du;ub=u+dt*a/2;b=rhs(ub);uc=u+dt*b/2;cc=rhs(uc);ud=u+dt*cc;d=rhs(ud);un=proj(u+dt*(a+2*b+2*cc+d)/6);dun=rhs(un);zn=z(un)
        g1,rg1,re1,v1,r21,m1,b1field=source(un,dun,j);S1=forcing(rg1,re1,j,j+1)
        cfl=dt*(max(np.sum(abs(v)/dx[:,None,None,None],axis=0).max(),np.sum(abs(v1)/dx[:,None,None,None],axis=0).max())+cvis);nsub=max(1,int(np.ceil(cfl/.95)));h=dt/nsub
        for sub in range(nsub):
            f=sub/nsub;b1=(sub+1)/nsub
            p=rotate(p,(1-f)*b0+f*b1field,h/2);p=.5*p+.5*step(step(p,(1-f)*v+f*v1,h,(1-f)*S0+f*S1),(1-b1)*v+b1*v1,h,(1-b1)*S0+b1*S1);p=rotate(p,(1-b1)*b0+b1*b1field,h/2)
        clock+=R0*2**j/nu**3*(zz+zn)*dt/2;u=un;du=dun;zz=zn;g=g1;rg=rg1;re=re1;v=v1;r2=r21;m=m1;S0=S1;b0=b1field
        t=(i+1)*dt;jump=bool(zz>=R0*2**(j+1))
        peak=max(peak,float(np.linalg.norm(g,axis=0).max()));maxC=max(maxC,float(np.linalg.norm(p[8+5*j:12+5*j],axis=0).max()));maxchain=max(maxchain,m['chain_relative'])
        if jump or (i+1)%max(1,round(.5/dt))==0:
            row=obs(t,zz,u,g,p,j,jump,m,clock);row.update(peak_scaled=peak,new_physical_response_sup_scaled=maxC,maxchain=maxchain,R3_Cphys_over_g3=(R0*2**j)**3*(maxC/l0**3)/((1+j)*np.log(2+j))**3);rows.append(row)
            print('record',j,'t',round(t,5),'Z/Z0',round(zz/R0,6),'coh',row['receiver']['coherence'],'within',row['receiver']['within'],'between',row['receiver']['between'],'error% ',100*row['max_observer_error']/max(row['Gmax'],1e-300),'chain',maxchain,'time',round(time.time()-start,1),'JUMP' if jump else '',flush=True)
            data=dict(rotation_aware=True,N=N.tolist(),Q=Q.tolist(),dt=dt,nu=nu,eps=eps,R0=float(R0),lambda0=float(l0),volume=float(V),E0=float(E0),rows=rows)
            open(output,'w').write(json.dumps(data,separators=(',',':')))
        if jump:
            if j+1>=J:break
            factor=((r2/lam2+16.**j)/(r2/lam2+16.**(j+1)))**1.5
            assert factor.max()<=(2/17)**1.5
            p*=factor;g*=factor;j+=1;p=np.concatenate([p,np.zeros((5,*Q))],axis=0);g,rg,re,v,r2,m,b0=source(u,du,j);S0=forcing(rg,re,j,j+1);clock=0.;peak=0.;maxC=0.;maxchain=0.
    return data
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--N',nargs=3,type=int,default=[12,96,12]);a.add_argument('--Q',nargs=3,type=int,default=[18,144,18]);a.add_argument('--dt',type=float,default=.02);a.add_argument('--nu',type=float,default=1e-5);a.add_argument('--eps',type=float,default=.002);a.add_argument('--J',type=int,default=5);a.add_argument('--T',type=float,default=9);a.add_argument('--out',required=True);a=a.parse_args();run(a.N,a.Q,a.dt,a.nu,a.eps,a.J,a.T,a.out)
