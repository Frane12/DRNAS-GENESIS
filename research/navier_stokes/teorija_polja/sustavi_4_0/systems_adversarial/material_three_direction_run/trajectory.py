import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft
import argparse,json,time

def run(N,dt,T,nu=.01):
    k1=fft.fftfreq(N)*N
    k=np.array(np.meshgrid(k1,k1,k1,indexing='ij'))
    k2=np.sum(k*k,axis=0)
    inv=np.zeros_like(k2); inv[k2>0]=1/k2[k2>0]
    cutoff=(N-1)//3
    mask=np.max(abs(k),axis=0)<=cutoff
    norm=N**3
    us=np.zeros((3,N,N,N),complex)
    for q,v,sine in [((1,0,0),(0,1,0),False),((0,1,1),(1,1,-1),False),((1,1,1),(1,-1,0),True),((0,0,1),(1,0,0),True)]:
        for sign in (-1,1):
            us[(slice(None),)+tuple((sign*np.array(q))%N)]=np.array(v)*(-sign*1j/2 if sine else .5)
    def rhs(u):
        w=1j*np.cross(k,u,axis=0)
        x=fft.ifftn(u,axes=(1,2,3),workers=2).real*norm
        y=fft.ifftn(w,axes=(1,2,3),workers=2).real*norm
        g=fft.fftn(np.cross(x,y,axis=0),axes=(1,2,3),workers=2)/norm
        g-=k*(np.sum(k*g,axis=0)*inv)
        return (g-nu*k2*u)*mask
    def phase(r):
        return np.exp(1j*(k[0]*r[0]+k[1]*r[1]+k[2]*r[2]))
    def dot(f,ph):
        return np.sum(f*ph,axis=(-1,-2,-3)).real
    def vel(u,r):
        return dot(u,phase(r))
    # Pad the retained spectrum so all products up to 2K are represented without alias.
    # This reconstructs the full canonical pressure of the finite field, not just
    # the pressure gradient retained by the Galerkin integrator.
    PN=fft.next_fast_len(4*cutoff+1)
    pk1=fft.fftfreq(PN)*PN
    pk=np.array(np.meshgrid(pk1,pk1,pk1,indexing='ij'))
    pk2=np.sum(pk*pk,axis=0); pinv=np.zeros_like(pk2); pinv[pk2>0]=1/pk2[pk2>0]
    ox=np.where(abs(k1)<=cutoff)[0]; px=(np.rint(k1[ox]).astype(int)%PN)
    def full_hessian(u,r):
        pu=np.zeros((3,PN,PN,PN),complex)
        pu[:,px[:,None,None],px[None,:,None],px[None,None,:]]=u[:,ox[:,None,None],ox[None,:,None],ox[None,None,:]]
        realu=fft.ifftn(pu,axes=(1,2,3),workers=2).real*PN**3
        phat=np.zeros((PN,PN,PN),complex)
        for i in range(3):
            for j in range(i,3):
                tij=fft.fftn(realu[i]*realu[j],workers=2)/PN**3
                phat-=tij*pk[i]*pk[j]*pinv*(1 if i==j else 2)
        pp=np.exp(1j*(pk[0]*r[0]+pk[1]*r[1]+pk[2]*r[2]))*phat
        return np.array([[-np.sum(pk[i]*pk[j]*pp).real for j in range(3)] for i in range(3)])
    def diag(u,r,t,du):
        ph=phase(r)
        v=dot(u,ph)
        A=np.array([dot(1j*ki*u,ph) for ki in k]).T
        S=(A+A.T)/2
        wh=1j*np.cross(k,u,axis=0)
        w=dot(wh,ph); lw=dot(-k2*wh,ph)
        G=np.array([dot(1j*ki*wh,ph) for ki in k]).T
        wdot=dot(1j*np.cross(k,du,axis=0),ph)+G@v
        W=w@w; prod=w@S@w; visc=nu*w@lw
        Y=prod+visc; Yact=w@wdot
        lam,V=np.linalg.eigh(S); frac=(V.T@w)**2/W
        H=full_hessian(u,r)
        LA=np.array([dot(-k2*1j*ki*u,ph) for ki in k]).T
        LS=(LA+LA.T)/2
        DtA=np.array([dot(1j*ki*du,ph) for ki in k]).T
        for ell in range(3):
            DtA+=v[ell]*np.array([dot(-k[ell]*ki*u,ph) for ki in k]).T
        DtS=(DtA+DtA.T)/2
        wi=V.T@w; wi_dot=V.T@wdot
        O=(A-A.T)/2
        def hand(B):
            BB=V.T@B@V
            J=np.zeros((3,3))
            for i in range(3):
                for j in range(i+1,3):
                    J[i,j]=-wi[i]*wi[j]*BB[i,j]/(lam[j]-lam[i])
                    J[j,i]=-J[i,j]
            return J
        JP=hand(-H); JR=hand(-O@O); JV=hand(nu*LS); JA=hand(DtS)
        mesh_stretch=lam*wi**2; mesh_visc=nu*wi*(V.T@lw)
        physical_rate=mesh_stretch+mesh_visc+(JP+JR+JV).sum(axis=1)
        actual_rate=wi*wi_dot+JA.sum(axis=1)
        return dict(t=t,r=r.tolist(),W=W,Y=Y,Yact=Yact,a=prod/W,projection_error=Yact-Y,
          principal_energy=(wi**2/2).tolist(),stretch=mesh_stretch.tolist(),direct_visc=mesh_visc.tolist(),
          Jp=JP.tolist(),Jr=JR.tolist(),Jv=JV.tolist(),physical_rate=physical_rate.tolist(),actual_rate=actual_rate.tolist(),
          direction_rate_res=(actual_rate-physical_rate).tolist(),hessian=H.tolist(),min_gap=float(min(np.diff(lam))),
          E=float(np.sum(abs(u)**2)/2),Z=float(np.sum(k2*abs(u)**2)/2),lam=lam.tolist(),frac=frac.tolist())
    u=us; r=np.array([0,np.pi/2,0.]); out=[]; steps=round(T/dt)
    stride=max(1,round(.01/dt))
    for j in range(steps+1):
        a=rhs(u); va=vel(u,r)
        if j%stride==0 or j==steps: out.append(diag(u,r,j*dt,a))
        if j==steps: break
        b=rhs(u+dt*a/2); vb=vel(u+dt*a/2,r+dt*va/2)
        c=rhs(u+dt*b/2); vc=vel(u+dt*b/2,r+dt*vb/2)
        d=rhs(u+dt*c); vd=vel(u+dt*c,r+dt*vc)
        u+=(dt/6)*(a+2*b+2*c+d); r+=(dt/6)*(va+2*vb+2*vc+vd)
    return dict(N=N,K=cutoff,dt=dt,T=T,nu=nu,outs=out)
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--N',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,default=.5);p.add_argument('--output',required=True)
    a=p.parse_args(); t=time.time(); result=run(a.N,a.dt,a.T);json.dump(result,open(a.output,'w'),indent=2)
    o=result['outs'];print('N,dt',a.N,a.dt,'secs',time.time()-t,'Ymin',min((x['Yact'],x['t']) for x in o),'Yend',o[-1]['Yact'],'maxres',max(abs(x['projection_error']) for x in o),flush=True)
