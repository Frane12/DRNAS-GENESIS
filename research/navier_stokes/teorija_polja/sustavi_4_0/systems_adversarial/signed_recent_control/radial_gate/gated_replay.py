"""Full unforced 3D periodic Galerkin evolution in orthonormal oblique coordinates.
Positive scalar radial observer, exact regularized directional loss and physical source split.
No artificial forcing or restart. The observer alone is diffusive and not a continuum certificate.
"""
import argparse,json,time,os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft
def run(N,Q,dt,nu,eps,J,T,delta0,gate0,output):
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
        geo=deriv(-A@A);pres=deriv(-H);rg=geo+pres;re=deriv(EA);vis=np.zeros_like(g);adv=np.zeros_like(A)
        delta=delta0/64.**j;h=np.linalg.norm(g,axis=-1);ss=np.sqrt(h*h+delta*delta);n0=np.divide(g,h[...,None],out=np.zeros_like(g),where=h[...,None]>0);mw=np.linalg.norm(w,axis=-1);we=np.divide(w,mw[...,None],out=np.zeros_like(w),where=mw[...,None]>0);gpar=dot(g[...,1:],we);mix=np.zeros_like(h);wdir=np.zeros_like(h);reg=np.zeros_like(h);zero=np.zeros_like(h);stable=np.zeros_like(h);direct_loss=np.zeros_like(h)
        for i in range(3):
            B=grad(1j*pk[i]*U);dg,ddg=deriv(B,True);vis-=nu*ddg;adv+=B*vv[...,i,None,None]
            dh=dot(dg,n0);tangent=dg-n0*dh[...,None];stable+=nu*(dot(tangent,tangent)+(delta/ss)**2*dh*dh)/ss;direct_loss+=nu*(dot(dg,dg)-(dot(g,dg)/ss)**2)/ss
            dgpar=dot(dg[...,1:],we);perp=dg[...,1:]-we*dgpar[...,None];valid=(h>0)&(mw>0);rot=np.divide(g[...,0]*dgpar-gpar*dg[...,0],h,out=np.zeros_like(h),where=valid)
            mix+=np.where(valid,nu*rot*rot/ss,0);wdir+=np.where(valid,nu*dot(perp,perp)/ss,0);reg+=np.where(valid,nu*(delta/ss)**2*dh*dh/ss,0);zero+=np.where(valid,0,nu*dot(dg,dg)/ss)
        rg+=vis
        direct=deriv(At+adv-grad(-nu*pk2*U))+vis
        denom=max(float(np.linalg.norm(direct,axis=-1).max()),1e-300)
        metrics=dict(chain_relative=float(np.linalg.norm(direct-rg-re,axis=-1).max()/denom),pressure_hessian_sup=float(np.linalg.norm(H,axis=(-1,-2)).max()),q_sup=float(abs(q).max()),e_sup=float(np.linalg.norm(re,axis=-1).max()),rmax=float(np.sqrt(r2.max())),physical_source_sup=float(np.linalg.norm(rg,axis=-1).max()))
        # Isotropic q/P exchange is transferred to J, and cancels in radial sum.
        b=w/np.sqrt(2);isoP=dot(b,g[...,1:]);isoq=-b*g[...,:1]
        pg=dot(g,geo)/ss-dot(g[...,1:],isoq)/ss
        pp=dot(g,pres)/ss-g[...,0]*isoP/ss
        pv=dot(g,vis)/ss
        rr=pg+pp+pv;ee=dot(g,re)/ss;kappa=stable/ss
        scale=max(float(stable.max()),1e-300)
        metrics.update(loss_split_relative=float(abs(stable-mix-wdir-reg-zero).max()/scale),loss_direct_relative=float(abs(stable-direct_loss).max()/scale),radial_source_relative=float(abs(rr-dot(g,rg)/ss).max()/max(float(abs(rr).max()),1e-300)),kappa_max=float(kappa.max()),loss_mean=float(stable.mean()),mix_mean=float(mix.mean()),omega_direction_mean=float(wdir.mean()),regularization_mean=float(reg.mean()),zero_mean=float(zero.mean()),delta=delta)
        costs=np.stack([pg,pp,pv,np.maximum(rr,0),np.maximum(-rr,0)])
        return ss,costs,ee,v,r2,kappa,metrics,(stable,mix,wdir,reg,zero),g[...,0]

    dx=2*np.pi/(Q*lens);cvis=2*nu*np.sum(1/dx**2)
    def step(p,v,h,S):
        mid=1-h*(np.sum(abs(v)/dx[:,None,None,None],axis=0)+cvis);assert np.min(mid)>=-1e-13
        r=p*mid
        for i in range(3):
            r+=np.roll(p,1,axis=i+1)*(h*np.maximum(v[i],0)/dx[i]+h*nu/dx[i]**2)
            r+=np.roll(p,-1,axis=i+1)*(h*np.maximum(-v[i],0)/dx[i]+h*nu/dx[i]**2)
        return r+h*S
    def gateforce(h,cost,e,kappa,j):
        level=gate0/8.**j;active=h>level
        return np.concatenate([np.zeros((1,*Q)),cost[:3]*active,e[None]*active,-(level*kappa*active)[None]],axis=0)
    def forcing(costs,e,j):
        n=2+5*(j+1);p=np.zeros((n,*Q));p[1]=e;p[2+5*j:7+5*j]=costs;return p
    def observe(t,zz,u,h,p,p0,j,jump,m,clock,loss,pureP):
        ix=np.unravel_index(np.argmax(h),h.shape)
        def recv(a):
            k=a[(slice(None),)+ix];v=k[2:].reshape(j+1,5);w=v[:,:3].sum(0);pos=v[:,3].sum();neg=v[:,4].sum();rad=float(w.sum());total=k[0]+k[1]+rad
            return dict(passive=float(k[0]),e=float(k[1]),geometry=float(w[0]),pressure=float(w[1]),viscosity=float(w[2]),positive=float(pos),negative=float(neg),signed=rad,source_identity_error=float(abs(rad-pos+neg)),replay=float(total),receiver_error=float(abs(total-h[ix])),per_record=v.tolist())
        a=recv(p);b=recv(p0);lossm=[float(x[ix]) for x in loss]
        vals=p[2:].reshape(j+1,5,*Q);vals0=p0[2:].reshape(j+1,5,*Q)
        assert np.min(vals[:,3:])>=-1e-12
        diff=float(np.maximum(vals[:,3:]-vals0[:,3:],0).max())
        reconstructed=p[:2].sum(0)+vals[:,:3].sum((0,1))
        return dict(t=t,Z=zz,E=energy(u),record=j,jump=jump,X=clock,hmax=float(h.max()),Pmax=float(np.maximum(pureP,0).max()),receiver=list(map(int,ix)),killed=a,unkilled=b,positive_attenuation=float(1-a['positive']/max(b['positive'],1e-300)),negative_attenuation=float(1-a['negative']/max(b['negative'],1e-300)),envelope_violation=diff,max_observer_error=float(abs(reconstructed-h).max()),loss_at_receiver=lossm,**m)
    j=0;du=rhs(u);h,cost,e,v,r2,kappa,m,loss,pureP=source(u,du,j);p=np.zeros((7,*Q));p[0]=h;p0=p.copy();S0=forcing(cost,e,j);G0=gateforce(h,cost,e,kappa,j);gate=np.zeros((6,*Q));gate[0]=np.maximum(h-gate0,0);rows=[];zz=z(u);clock=0.;start=time.time();peak=0.;maxC=0.;maxchain=0.
    for i in range(round(T/dt)):
        a=du;ub=u+dt*a/2;b=rhs(ub);uc=u+dt*b/2;cc=rhs(uc);ud=u+dt*cc;d=rhs(ud);un=proj(u+dt*(a+2*b+2*cc+d)/6);dun=rhs(un);zn=z(un)
        h1,cost1,e1,v1,r21,kappa1,m1,loss1,pureP1=source(un,dun,j);S1=forcing(cost1,e1,j);G1=gateforce(h1,cost1,e1,kappa1,j)
        cfl=dt*(max(np.sum(abs(v)/dx[:,None,None,None],axis=0).max(),np.sum(abs(v1)/dx[:,None,None,None],axis=0).max())+cvis);nsub=max(1,int(np.ceil(cfl/.95)));hh=dt/nsub
        for sub in range(nsub):
            f=sub/nsub;b1=(sub+1)/nsub;vv=(1-f)*v+f*v1;ww=(1-b1)*v+b1*v1;sa=(1-f)*S0+f*S1;sb=(1-b1)*S0+b1*S1
            p*=np.exp(-.5*hh*((1-f)*kappa+f*kappa1));p=.5*p+.5*step(step(p,vv,hh,sa),ww,hh,sb);p*=np.exp(-.5*hh*((1-b1)*kappa+b1*kappa1))
            p0=.5*p0+.5*step(step(p0,vv,hh,sa),ww,hh,sb)
            gate*=np.exp(-.5*hh*((1-f)*kappa+f*kappa1));gate=.5*gate+.5*step(step(gate,vv,hh,(1-f)*G0+f*G1),ww,hh,(1-b1)*G0+b1*G1);gate*=np.exp(-.5*hh*((1-b1)*kappa+b1*kappa1))
        clock+=R0*2**j/nu**3*(zz+zn)*dt/2;u=un;du=dun;zz=zn;h=h1;cost=cost1;e=e1;v=v1;r2=r21;kappa=kappa1;m=m1;loss=loss1;pureP=pureP1;S0=S1;G0=G1
        t=(i+1)*dt;jump=bool(zz>=R0*2**(j+1))
        peak=max(peak,float(h.max()));maxC=max(maxC,float(np.maximum(p[2+5*j:5+5*j].sum(0),0).max()));maxchain=max(maxchain,m['chain_relative'])
        if jump or (i+1)%max(1,round(.5/dt))==0:
            row=observe(t,zz,u,h,p,p0,j,jump,m,clock,loss,pureP);row.update(peak_scaled=peak,new_physical_signed_sup_scaled=maxC,maxchain=maxchain,R3_Cphys_over_g3=(R0*2**j)**3*(maxC/l0**3)/((1+j)*np.log(2+j))**3);level=gate0/8.**j;actual_excess=np.maximum(h-level,0);upper=gate.sum(0);ix=tuple(row['receiver']);row.update(gate_level=level,gate_active_fraction=float(np.mean(h>level)),gate_max_excess=float(actual_excess.max()),gate_upper_at_receiver=float(upper[ix]),gate_excess_at_receiver=float(actual_excess[ix]),gate_upper_violation=float(np.maximum(actual_excess-upper,0).max()),gate_current_source_sup=float(np.maximum(G0.sum(0),0).max()),gate_parts_at_receiver=gate[(slice(None),)+ix].tolist());rows.append(row)
            print('record',j,'t',round(t,5),'Z/Z0',round(zz/R0,6),'atten+',row['positive_attenuation'],'atten-',row['negative_attenuation'],'killed signed',row['killed']['signed'],'unkilled signed',row['unkilled']['signed'],'err%',100*row['max_observer_error']/row['hmax'],'loss split',m['loss_split_relative'],'time',round(time.time()-start,1),'JUMP' if jump else '',flush=True)
            data=dict(N=N.tolist(),Q=Q.tolist(),dt=dt,nu=nu,eps=eps,delta0=delta0,gate0=gate0,R0=float(R0),lambda0=float(l0),volume=float(V),E0=float(E0),rows=rows)
            open(output,'w').write(json.dumps(data,separators=(',',':')))
        if jump:
            if j+1>=J:break
            new=source(u,du,j+1);factor=new[0]/h;assert factor.max()<=(2/17)**1.5+1e-12
            p*=factor;p0*=factor;gate*=factor;j+=1;p=np.concatenate([p,np.zeros((5,*Q))],axis=0);p0=np.concatenate([p0,np.zeros((5,*Q))],axis=0);h,cost,e,v,r2,kappa,m,loss,pureP=new;S0=forcing(cost,e,j);G0=gateforce(h,cost,e,kappa,j);clock=0.;peak=0.;maxC=0.;maxchain=0.
    return data
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--N',nargs=3,type=int,default=[12,96,12]);a.add_argument('--Q',nargs=3,type=int,default=[18,144,18]);a.add_argument('--dt',type=float,default=.02);a.add_argument('--nu',type=float,default=1e-5);a.add_argument('--eps',type=float,default=.002);a.add_argument('--J',type=int,default=4);a.add_argument('--T',type=float,default=6);a.add_argument('--delta0',type=float,default=.001);a.add_argument('--gate0',type=float,default=.1);a.add_argument('--out',required=True);a=a.parse_args();run(a.N,a.Q,a.dt,a.nu,a.eps,a.J,a.T,a.delta0,a.gate0,a.out)

