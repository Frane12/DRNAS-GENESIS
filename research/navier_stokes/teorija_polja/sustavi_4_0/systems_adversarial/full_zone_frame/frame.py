import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft,optimize
import argparse,json,time

def run(N,dt,T,case,nu=.02,sample=.05,peak0=5.):
    n=np.rint(fft.fftfreq(N)*N).astype(int); k=np.array(np.meshgrid(n,n,n,indexing='ij')); k2=np.sum(k*k,axis=0); inv=np.zeros_like(k2,dtype=float); inv[k2>0]=1/k2[k2>0]; K=(N-1)//3; mask=np.max(abs(k),axis=0)<=K
    def I(a): return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*N**3
    def F(a): return fft.fftn(a,axes=(-3,-2,-1),workers=2)/N**3
    def proj(a): return (a-k*(np.sum(k*a,axis=0)*inv))*mask
    ref=96; x=np.array(np.meshgrid(*([np.arange(ref)*2*np.pi/ref-np.pi]*3),indexing='ij'))
    def loc(center): return (x-np.array(center)[:,None,None,None]+np.pi)%(2*np.pi)-np.pi
    def bump(r,L):
        q=np.sum(r*r,axis=0)/L**2
        return np.exp(-q/np.maximum(1-q,1e-14))*(q<1)
    def impulse(c,width,axis):
        r=loc(c); q=np.sum((r/np.array(width)[:,None,None,None])**2,axis=0)
        return np.array(axis)[:,None,None,None]*np.exp(-q/2)*bump(r,2.95)
    if case=='pulse': V=impulse([.16,-.17,.23],[.62,.76,.83],[1.,.4,-.6])
    elif case=='linear':
        r=loc([.11,-.19,.25]); A=np.array([[-.7,-.6,.25],[.6,-.3,-.4],[.16,.5,1.]])
        ar=np.einsum('ij,jxyz->ixyz',A,r); V=-np.cross(r,ar,axis=0)/3*bump(r,2.85)
    elif case=='linear_smooth':
        r=loc([.11,-.19,.25]); A=np.array([[-.7,-.6,.25],[.6,-.3,-.4],[.16,.5,1.]])
        rs=np.sin(r); ar=np.einsum('ij,jxyz->ixyz',A,rs); V=-np.cross(rs,ar,axis=0)/3*np.exp(np.sum(np.cos(r)-1,axis=0)/.9**2)
    elif case=='irregular':
        V=impulse([-.55,.1,.24],[.65,.91,.72],[1,.2,-.4])+ .81*impulse([.44,.5,-.32],[.78,.6,.85],[-.3,1,.6])-.92*impulse([.28,-.72,.45],[.8,.67,.95],[.42,.3,1.])
    else: raise ValueError(case)
    rk1=np.rint(fft.fftfreq(ref)*ref).astype(int); rk=np.array(np.meshgrid(rk1,rk1,rk1,indexing='ij')); VH=fft.fftn(V,axes=(-3,-2,-1),workers=2)/ref**3; UH=1j*np.cross(rk,VH,axis=0); WH=1j*np.cross(rk,UH,axis=0); WH*=np.max(abs(rk),axis=0)<=31; WR=fft.ifftn(WH,axes=(-3,-2,-1),workers=2).real*ref**3; scale=peak0/np.sqrt(np.sum(WR**2,axis=0)).max(); ix=n%ref; u=proj(1j*np.cross(k,VH[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]],axis=0))*scale
    def rhs(u):
        v=I(u); w=I(1j*np.cross(k,u,axis=0)); return proj(F(np.cross(v,w,axis=0)))-nu*k2*u
    PN=fft.next_fast_len(4*K+1); pn=np.rint(fft.fftfreq(PN)*PN).astype(int); pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij')); pk2=np.sum(pk*pk,axis=0); pinv=np.zeros_like(pk2,dtype=float);pinv[pk2>0]=1/pk2[pk2>0]
    ox=np.where(abs(n)<=K)[0]; px=n[ox]%PN; active=mask.ravel(); kv=k.reshape(3,-1)[:,active]
    def up(a):
        r=np.zeros(a.shape[:-3]+(PN,PN,PN),complex);r[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return r
    def pI(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*PN**3
    def pF(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/PN**3
    def phat(u):
        v=pI(up(u)); p=np.zeros((PN,PN,PN),complex)
        for i in range(3):
            for j in range(i,3):p-=pF(v[i]*v[j])*pk[i]*pk[j]*pinv*(1 if i==j else 2)
        return p
    # Full-field padded diagnostic in one actual NS trajectory.
    def diag(u,t):
        vec=lambda a: np.moveaxis(a,0,-1)
        mat=lambda a: np.moveaxis(a,(0,1),(-2,-1))
        dot=lambda a,b: np.einsum('...i,...i->...',a,b)
        mv=lambda A,b: np.einsum('...ij,...j->...i',A,b)
        mm=lambda A,B: A@B
        grad=lambda a: mat(np.array([[pI(1j*pk[j]*a[i]) for j in range(3)] for i in range(3)]))
        sym=lambda A:(A+A.swapaxes(-1,-2))*.5
        uP=up(u); wh=1j*np.cross(k,u,axis=0); wp=up(wh); duP=up(rhs(u))
        v=vec(pI(uP)); w=vec(pI(wp)); A=grad(uP); S=sym(A); O=(A-A.swapaxes(-1,-2))*.5
        p=phat(u)
        H=mat(np.array([[pI(-pk[i]*pk[j]*p) for j in range(3)] for i in range(3)]))
        d=nu*vec(pI(-pk2*wp)); D=nu*sym(grad(-pk2*uP))
        # R = actual Galerkin acceleration minus full pointwise acceleration.
        adv=mv(A,v); rh=duP+pF(np.moveaxis(adv,-1,0))+1j*pk*p+nu*pk2*uP
        rA=grad(rh); rS=sym(rA); rw=vec(pI(1j*np.cross(pk,rh,axis=0)))
        Fv=mv(S,w); m=dot(w,w); P=dot(w,Fv); Q=dot(Fv,Fv)
        alpha=np.divide(P,m,out=np.zeros_like(P),where=m>1e-30)
        wm=dot(w,d); wF=dot(w,Fv)
        amp=2*alpha*(wF+wm)
        turn=2*(Q-alpha*P)
        turnd=2*(dot(Fv,d)-alpha*wm)
        B=[-mm(S,S),-mm(O,O),-H,D]
        names=['self','rotation','pressure','visc_strain']
        lam,V=np.linalg.eigh(S); z=np.einsum('...ji,...j->...i',V,w)
        gapscale=np.maximum(1,np.linalg.norm(S,axis=(-2,-1))); gap=np.diff(lam,axis=-1)
        close=gap<=1e-7*gapscale[...,None]
        # All inter-cluster exchange uses the exact gap-cancelled product formula.
        cross={(0,1):~close[...,0],(1,2):~close[...,1],(0,2):~(close[...,0]&close[...,1])}
        data={'amplitude':amp,'vortex_turn_stretch':turn,'vortex_turn_diffusion':turnd}
        aux={}; Gnorm2=np.zeros_like(m); Jnorm2=np.zeros_like(m); square=np.zeros_like(m)
        H_eff=V.swapaxes(-1,-2)@(H-D)@V
        for (i,j),sel in cross.items():
            gg=z[...,i]*z[...,j]*sel; jj=H_eff[...,i,j]*sel
            Gnorm2+=2*gg*gg; Jnorm2+=2*jj*jj; square+=.5*(gg+2*jj)**2
        for name,b in zip(names,B):
            bv=V.swapaxes(-1,-2)@b@V
            full=dot(w,mv(b,w))
            pair={f'{name}_pair_{i}{j}':2*z[...,i]*z[...,j]*bv[...,i,j]*sel for (i,j),sel in cross.items()}
            aux.update(pair); frame=sum(pair.values())
            data[name+'_frame']=frame
            data[name+'_within']=full-frame
        aux.update({'frame_geometry_norm2':Gnorm2,'frame_joint_capacity':Jnorm2,'frame_joint_square_loss':square,
                    'frame_joint_work':data['rotation_frame']+data['pressure_frame']+data['visc_strain_frame']})
        data['projection']=2*dot(Fv,rw)+dot(w,mv(rS,w))
        actual=sum(data.values())
        # Independent derivative from Galerkin du, full material transport plus all exact sources.
        dwP=1j*np.cross(pk,duP,axis=0)
        wt=vec(pI(dwP)); St=sym(grad(duP))
        Pt=2*dot(Fv,wt)+dot(w,mv(St,w))
        mt=2*dot(w,wt)
        # Material derivative of P and m from exact spatial differentiation, independently.
        wgrad=grad(wp)
        advw=mv(wgrad,v)
        advA=np.zeros_like(A)
        for kidx in range(3): advA+=v[...,kidx,None,None]*grad(1j*pk[kidx]*uP)
        advS=sym(advA)
        materialP=Pt+2*dot(Fv,advw)+dot(w,mv(advS,w))
        materialm=mt+2*dot(w,advw)
        mfull=2*dot(w,Fv+d+rw)
        # Four smooth intensity zones, fixed thresholds relative to initial scale 5^2.
        c=np.array([.25**2,.5**2,.75**2])*25.
        h=[m/(m+ci) for ci in c]; dh=[ci/(m+ci)**2 for ci in c]
        chi=[1-h[0],h[0]-h[1],h[1]-h[2],h[2]]
        dchi=[-dh[0],dh[0]-dh[1],dh[1]-dh[2],dh[2]]
        zs=[]
        for W,Wm in zip(chi,dchi):
            y={key:float(np.mean(W*val)) for key,val in data.items()}
            y.update({key:float(np.mean(W*val)) for key,val in aux.items()})
            y['recruitment']=float(np.mean(Wm*mfull*P))
            y['material_sum']=float(np.mean(W*actual))
            y['signed_eulerian_derivative']=float(np.mean(W*Pt+Wm*mt*P))
            y['zone_balance']=y['material_sum']+y['recruitment']-y['signed_eulerian_derivative']
            y['P']=float(np.mean(W*P));y['volume']=float(W.mean())
            y['Q']=float(np.mean(W*Q))
            zs.append(y)
        return dict(t=t, P=float(P.mean()),Q=float(Q.mean()),Z=float(m.mean()/2),maxrho=float(np.sqrt(m.max())),zones=zs,
                    closure_P=float(np.max(abs(actual-materialP))),closure_m=float(np.max(abs(mfull-materialm))),
                    pressure_rotation_cancel=float(np.max(abs(data['rotation_frame']+data['rotation_within']))),
                    rotation_formula=float(np.max(abs(data['rotation_frame']+Gnorm2/4))),joint_square_formula=float(np.max(abs(aux['frame_joint_work']-Jnorm2+square))),
                    cluster_fraction=float(np.any(close,axis=-1).mean()),projection_abs=float(np.mean(abs(data['projection']))),
                    sum_transport=float(np.mean(materialP-Pt)),full_Pt=float(Pt.mean()))
    out=[];steps=round(T/dt);stride=round(sample/dt)
    for j in range(steps+1):
        if j%stride==0 or j==steps:
            row=diag(u,j*dt);out.append(row); print(case,N,j*dt,row['P'],row['maxrho'],row['closure_P'],max(abs(z['zone_balance']) for z in row['zones']),flush=True)
        if j==steps:break
        a=rhs(u);bb=rhs(u+.5*dt*a);c=rhs(u+.5*dt*bb);d=rhs(u+dt*c);u+=dt/6*(a+2*bb+2*c+d)
    return dict(case=case,N=N,PN=PN,K=K,nu=nu,dt=dt,T=T,rows=out)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--N',type=int);p.add_argument('--dt',type=float);p.add_argument('--T',type=float,default=.2);p.add_argument('--case');p.add_argument('--out');p.add_argument('--sample',type=float,default=.05);a=p.parse_args();json.dump(run(a.N,a.dt,a.T,a.case,sample=a.sample),open(a.out,'w'),indent=2)
