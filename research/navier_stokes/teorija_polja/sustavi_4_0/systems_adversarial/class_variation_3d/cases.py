import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft
import argparse,json,time
def run(N,dt,T,diagN=64,sample=.025,nu=.01,delta=.2,sgn=-1,seed=-1):
    def grids(n):
        k1=np.rint(fft.fftfreq(n)*n).astype(int); k=np.array(np.meshgrid(k1,k1,k1,indexing='ij'))
        k2=np.sum(k*k,axis=0); inv=np.zeros_like(k2,dtype=float); inv[k2>0]=1/k2[k2>0]
        return k1,k,k2,inv
    k1,k,k2,inv=grids(N); K=(N-1)//3; mask=np.max(abs(k),axis=0)<=K
    norm=N**3
    def ifft(a): return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*norm
    def fftn(a): return fft.fftn(a,axes=(-3,-2,-1),workers=2)/norm
    u=np.zeros((3,N,N,N),complex)
    for q,v,sine in [((1,0,0),(0,1,0),False),((0,1,1),(1,1,-1),False),((1,1,1),(1,-1,0),True),((0,0,1),(1,0,0),True)]:
        for sign in (-1,1):
            u[(slice(None),)+tuple((sign*np.array(q))%N)]=sgn*np.array(v)*(-sign*1j/2 if sine else .5)
    if seed>=0:
        u*=0
        rng=np.random.default_rng(seed)
        modes=[(1,0,0),(0,1,1),(1,1,1),(0,0,1),(1,1,0),(0,1,0),(1,0,1),(1,-1,1)]
        for q in modes:
            q=np.array(q); a=rng.normal(size=3); b=rng.normal(size=3)
            a-=q*(a@q)/(q@q); b-=q*(b@q)/(q@q)
            for sign in (-1,1): u[(slice(None),)+tuple((sign*q)%N)]=sgn*(a-sign*1j*b)/2
        u*=np.sqrt(3.5/(np.sum(k2*abs(u)**2)/2))
    w0=ifft(1j*np.cross(k,u,axis=0)); W0=np.sum(w0*w0,axis=0)
    Wref=float(W0.mean()); m=fftn(.25+.5*W0/W0.max())*mask
    def rhs(u,m):
        wh=1j*np.cross(k,u,axis=0); v=ifft(u); w=ifft(wh); mr=ifft(m)
        g=fftn(np.cross(v,w,axis=0))
        g-=k*(np.sum(k*g,axis=0)*inv)
        dm=-1j*np.sum(k*fftn(v*mr),axis=0)*mask
        return (g-nu*k2*u)*mask,dm
    assert diagN>=4*K+1
    pk1,pk,pk2,pinv=grids(diagN); pn=diagN**3
    ox=np.where(abs(k1)<=K)[0]; px=k1[ox]%diagN
    def up(a):
        res=np.zeros(a.shape[:-3]+(diagN,diagN,diagN),complex)
        res[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]]
        return res
    def I(a): return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*pn
    def F(a): return fft.fftn(a,axes=(-3,-2,-1),workers=2)/pn
    def grad(a): return np.stack([I(1j*ki*a) for ki in pk],axis=-1)
    def sym(A): return (A+np.swapaxes(A,-1,-2))/2
    def crossmat(A): return (A-np.swapaxes(A,-1,-2))/2
    def inner(x,y): return np.sum(x*y,axis=-1)
    def cut(s):
        h=np.clip(s-1,0,1); return h*h*(3-2*h),6*h*(1-h)
    def diag(u,m,du,dm,t):
        uh=up(u); mh=up(m); duh=up(du); dmh=up(dm)
        v=np.moveaxis(I(uh),0,-1); m=I(mh)
        A=np.moveaxis(grad(uh),0,-2); S=sym(A); O=crossmat(A)
        wh=1j*np.cross(pk,uh,axis=0); w=np.moveaxis(I(wh),0,-1); lw=np.moveaxis(I(-pk2*wh),0,-1); W=inner(w,w)
        LA=np.moveaxis(grad(-pk2*uh),0,-2); LS=sym(LA)
        # actual material derivatives of the finite Galerkin trajectory
        DA=np.moveaxis(grad(duh),0,-2)
        for ell in range(3): DA+=v[...,ell,None,None]*np.moveaxis(grad(1j*pk[ell]*uh),0,-2)
        DSact=sym(DA)
        Dwa=np.moveaxis(I(1j*np.cross(pk,duh,axis=0)),0,-1)
        wg=[]
        for ell in range(3):
            wd=np.moveaxis(I(1j*pk[ell]*wh),0,-1); wg.append(wd)
            Dwa+=v[...,ell,None]*wd
        gm=grad(mh); Dm=I(dmh)+inner(v,gm)
        # full canonical pressure from all retained-product frequencies in padded grid.
        phat=np.zeros((diagN,diagN,diagN),complex)
        for i in range(3):
            for j in range(i,3):
                phat-=F(v[...,i]*v[...,j])*pk[i]*pk[j]*pinv*(1 if i==j else 2)
        H=np.empty(S.shape)
        for i in range(3):
            for j in range(i,3): H[...,i,j]=H[...,j,i]=I(-pk[i]*pk[j]*phat)
        OO=O@O
        DSfull=-(S@S)-OO-H+nu*LS; Dwfull=(S@w[...,None])[...,0]+nu*lw
        P=inner(w,(S@w[...,None])[...,0]); D=nu*inner(w,lw)
        Y=P+D; Ya=inner(w,Dwa)
        ev,V=np.linalg.eigh(S); wi=(np.swapaxes(V,-1,-2)@w[...,None])[...,0]
        Li=ev*wi**2; vi=nu*wi*(np.swapaxes(V,-1,-2)@lw[...,None])[...,0]
        gap=np.diff(ev,axis=-1); p1,p1d=cut(gap[...,0]/delta); p2,p2d=cut(gap[...,1]/delta)
        c=p1*p2
        def rot(B): return np.swapaxes(V,-1,-2)@B@V
        def rate_mask(B):
            ld=np.diagonal(rot(B),axis1=-2,axis2=-1); gd=np.diff(ld,axis=-1)
            return p1d*gd[...,0]*p2/delta+p2d*gd[...,1]*p1/delta
        dcf=rate_mask(DSfull); dca=rate_mask(DSact)
        def hand(B):
            bb=rot(B); J=np.zeros(S.shape)
            for i in range(3):
                for j in range(i+1,3):
                    np.divide(-c*wi[...,i]*wi[...,j]*bb[...,i,j],ev[...,j]-ev[...,i],out=J[...,i,j],where=c>0)
                    J[...,j,i]=-J[...,i,j]
            return J
        JP=hand(-H); JR=hand(-OO); JV=hand(nu*LS); JA=hand(DSact)
        e=.5*wi**2
        def cat(x,y): return np.concatenate([x,y[...,None]],axis=-1)
        energy=cat(c[...,None]*e,(1-c)*W/2)
        stretch=cat(c[...,None]*Li,(1-c)*P)
        visc=cat(c[...,None]*vi,(1-c)*D)
        def exch(J): return cat(J.sum(axis=-1),np.zeros_like(W))
        maskf=cat(dcf[...,None]*e,-dcf*W/2); maska=cat(dca[...,None]*e,-dca*W/2)
        ratef=stretch+visc+exch(JP+JR+JV)+maskf
        actualdi=c[...,None]*wi*(np.swapaxes(V,-1,-2)@Dwa[...,None])[...,0]+JA.sum(axis=-1)
        ratea=cat(actualdi,(1-c)*Ya)+maska
        b=W/(W+Wref)
        Db=2*Wref*Ya/(W+Wref)**2
        zones=np.stack([m*b,m*(1-b),(1-m)*b,(1-m)*(1-b)],axis=-1)
        gb=np.stack([2*Wref*inner(w,wd)/(W+Wref)**2 for wd in wg],axis=-1)
        gz=np.stack([gm*b[...,None]+m[...,None]*gb,gm*(1-b[...,None])-m[...,None]*gb,-gm*b[...,None]+(1-m[...,None])*gb,-gm*(1-b[...,None])-(1-m[...,None])*gb],axis=-2)
        C=-4*np.prod(ev,axis=-1)
        A2=A@A; Bten=A2-np.trace(A2,axis1=-2,axis2=-1)[...,None,None]*np.eye(3)/2
        flux=(Bten@v[...,None])[...,0]
        pd=(zones*(P-C)[...,None]).mean(axis=(0,1,2))
        flux4=-(4/3)*(gz*flux[...,None,:]).sum(axis=-1).mean(axis=(0,1,2))
        zoneC=(zones*C[...,None]).mean(axis=(0,1,2))
        zoneP=(zones*P[...,None]).mean(axis=(0,1,2))
        dzones=np.stack([Dm*b+m*Db,Dm*(1-b)-m*Db,-Dm*b+(1-m)*Db,-Dm*(1-b)-(1-m)*Db],axis=-1)
        def integ(a,b=zones):
            return b.reshape(-1,4).T@a.reshape(-1,a.shape[-1])/pn
        def record(a): return integ(a).tolist()
        s=dict(t=t,E=float(np.sum(abs(u)**2)/2),Z=float(np.sum(k2*abs(u)**2)/2),m_range=[float(m.min()),float(m.max())],
            m_res=float(np.sqrt((Dm**2).mean())),zone_volume=zones.mean(axis=(0,1,2)).tolist(),
            storage=record(energy),stretch=record(stretch),direct_visc=record(visc),Jp=record(exch(JP)),Jr=record(exch(JR)),Jv=record(exch(JV)),
            spectral_recruit=record(maskf),zone_recruit=integ(energy,dzones).tolist(),
            rateFull=(integ(ratef)+integ(energy,dzones)).tolist(),rateActual=(integ(ratea)+integ(energy,dzones)).tolist(),
            zoneC=zoneC.tolist(),zoneP=zoneP.tolist(),Betchov_flux=flux4.tolist(),Betchov_closure=(pd-flux4).tolist(),
            fullY=float(Y.mean()),actualY=float(Ya.mean()),trace_res=float(np.max(abs(ratef.sum(axis=-1)-Y))),
            actual_trace_res=float(np.max(abs(ratea.sum(axis=-1)-Ya))),projection_rms=float(np.sqrt(((ratef-ratea)**2).mean())),
            poisson_rms=float(np.sqrt(((np.trace(H,axis1=-2,axis2=-1)+np.trace(A@A,axis1=-2,axis2=-1))**2).mean())))
        return s
    out=[]; steps=round(T/dt); stride=max(1,round(sample/dt))
    for j in range(steps+1):
        a,b=rhs(u,m)
        if j%stride==0 or j==steps:
            o=diag(u,m,a,b,j*dt);out.append(o)
            print(N,j*dt,o['Z'],o['projection_rms'],o['m_res'],flush=True)
        if j==steps: break
        c,d=rhs(u+a*dt/2,m+b*dt/2)
        e,f=rhs(u+c*dt/2,m+d*dt/2)
        g,h=rhs(u+e*dt,m+f*dt)
        u+=(dt/6)*(a+2*c+2*e+g);m+=(dt/6)*(b+2*d+2*f+h)
    return dict(N=N,K=K,dt=dt,T=T,diagN=diagN,nu=nu,delta=delta,sgn=sgn,seed=seed,Wref=Wref,outs=out)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--N',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,default=.5)
    p.add_argument('--diagN',type=int,default=64);p.add_argument('--sample',type=float,default=.025);p.add_argument('--delta',type=float,default=.2)
    p.add_argument('--sgn',type=int,default=-1);p.add_argument('--seed',type=int,default=-1);p.add_argument('--output',required=True)
    a=p.parse_args();start=time.time();r=run(a.N,a.dt,a.T,a.diagN,a.sample,delta=a.delta,sgn=a.sgn,seed=a.seed)
    json.dump(r,open(a.output,'w'),indent=2); print('completed',time.time()-start,flush=True)
