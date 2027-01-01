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
    def diag(u,t):
        wh=1j*np.cross(k,u,axis=0); du=rhs(u); dwh=1j*np.cross(k,du,axis=0)
        def coeff(a):return a.reshape(a.shape[:-3]+(-1,))[...,active]
        U,W,DU,DW=map(coeff,[u,wh,du,dwh]);
        def evalv(a,ph):return (a@ph).real
        def evgrad(a,ph):return (a@(1j*kv*ph).T).real
        def obj(r):
            ph=np.exp(1j*(r@kv)); w=evalv(W,ph); gw=evgrad(W,ph);return -w@w,-2*gw.T@w
        grid=pI(up(wh)); norm2=np.sum(grid*grid,axis=0); start=np.array(np.unravel_index(np.argmax(norm2),norm2.shape))*2*np.pi/PN
        fit=optimize.minimize(obj,start,jac=True,method='BFGS',options={'gtol':1e-8,'maxiter':30});r=fit.x%(2*np.pi);ph=np.exp(1j*(r@kv));
        v=evalv(U,ph); A=evgrad(U,ph); S=(A+A.T)/2; O=(A-A.T)/2; w=evalv(W,ph); rho=np.linalg.norm(w); xi=w/rho; Gw=evgrad(W,ph); gw=Gw.T@xi; G=(Gw-np.outer(xi,gw))/rho; C=np.zeros((3,3));
        Hessw=np.array([[evalv(W,-kv[i]*kv[j]*ph) for j in range(3)] for i in range(3)])
        Hessrho=(Gw.T@Gw-np.outer(gw,gw))/rho+np.einsum('ijk,k->ij',Hessw,xi); C=-Hessrho/rho+np.outer(gw,gw)/rho**2
        lw=evalv(W,-np.sum(kv*kv,axis=0)*ph); lu=evalv(U,-np.sum(kv*kv,axis=0)*ph)
        alpha=xi@S@xi; b=S@xi-alpha*xi; kk=np.sum(G*G); f=alpha-nu*kk-nu*np.trace(C)
        # choose deterministic physical tangent basis; orientations changing with time are NOT treated as fixed
        e=np.eye(3)[np.argmin(abs(xi))]; e1=np.cross(xi,e); e1/=np.linalg.norm(e1); e2=np.cross(xi,e1); R=np.column_stack([e1,e2,xi]); Tmat=R.T@G@R; aa,bb,cc,dd,ee=Tmat[0,0],Tmat[0,1],Tmat[0,2],Tmat[1,0],Tmat[1,2]
        losses=np.array([2*aa**2+(bb+dd)**2/2,(bb-dd)**2/2,cc**2+ee**2,xi@C@xi,np.trace(C)-xi@C@xi])*nu
        p=phat(u); pp=p*np.exp(1j*np.einsum('i,ixyz->xyz',r,pk)); gp=np.array([(1j*pk[i]*pp).sum().real for i in range(3)]); Hp=np.array([[(-pk[i]*pk[j]*pp).sum().real for j in range(3)] for i in range(3)])
        mix=np.zeros(3); gradA=[]
        for i in range(3):
            D=evgrad(U,1j*kv[i]*ph); mix+=(D+D.T)/2@Gw[:,i];gradA.append(D)
        LF=-Hp@w-2*nu*mix
        # Galerkin actual F response: L(Aω)= (D_t A)ω+A D_tω −ν [(∆A)ω+A∆ω+2Σ∂A∂ω]
        Dta=evgrad(DU,ph)+sum(v[i]*gradA[i] for i in range(3)); Dtw=evalv(DW,ph)+Gw@v; lapA=evgrad(U,-np.sum(kv*kv,axis=0)*ph)
        LFactual=Dta@w+A@Dtw-nu*(lapA@w+A@lw+2*sum(gradA[i]@Gw[:,i] for i in range(3)))
        dtu=evalv(DU,ph)+A@v; vorticity_rhs=S@w+nu*lw; velocity_rhs=-gp+nu*lu
        return dict(t=t,x=r.tolist(),rho=rho,grad_rho_norm=float(np.linalg.norm(gw)),C_eigs=np.linalg.eigvalsh(C).tolist(),alpha=alpha,b=R.T@b,losses=losses,f=f,peak_rate_actual=float(xi@evalv(DW,ph)/rho),direction_loss_remainder=float(nu*kk-sum(losses[:3])),curvature_trace_remainder=float(nu*np.trace(C)-sum(losses[3:])),
          omega_cart=w,velocity_cart=v,stretch_cart=S@w,visc_omega_cart=nu*lw,omega_resultant=vorticity_rhs,omega_resultant_local=R.T@vorticity_rhs,omega_actual=Dtw,omega_rhs_res=float(np.linalg.norm(vorticity_rhs-Dtw)),pressure_force_cart=-gp,visc_velocity_cart=nu*lu,velocity_resultant=velocity_rhs,velocity_actual=dtu,velocity_rhs_res=float(np.linalg.norm(velocity_rhs-dtu)),H_pressure=Hp,H_trace_res=float(np.trace(Hp)+np.trace(A@A)),F_pressure_cart=-Hp@w,F_viscmixed_cart=-2*nu*mix,F_resultant=LF,F_resultant_local=R.T@LF,F_actual=LFactual,F_rhs_res=float(np.linalg.norm(LF-LFactual)),divxi=float(np.trace(G)),Z=float(np.sum(k2*abs(u)**2)/2),E=float(np.sum(abs(u)**2)/2))
    def enc(o):return o.tolist() if isinstance(o,np.ndarray) else float(o)
    def particle(u,r,J):
        ph=np.exp(1j*(r@kv)); U=u.reshape(3,-1)[:,active]; v=(U@ph).real; A=(U@(1j*kv*ph).T).real
        return v,A@J
    def particle_omega(u,r):
        ph=np.exp(1j*(r@kv)); U=u.reshape(3,-1)[:,active]; return (1j*np.cross(kv,U,axis=0)@ph).real
    out=[];steps=round(T/dt);stride=round(sample/dt);r=None;J=np.eye(3)
    for j in range(steps+1):
        if j%stride==0 or j==steps:
            row=diag(u,j*dt)
            if r is None:r=np.array(row['x'])
            wl=particle_omega(u,r); stretch=np.linalg.svd(J,compute_uv=False); distance=(np.array(row['x'])-r+np.pi)%(2*np.pi)-np.pi
            row.update(particle_x=r%(2*np.pi),particle_omega=wl,particle_rho=np.linalg.norm(wl),particle_distance=np.linalg.norm(distance),material_stretches=stretch,material_det=np.linalg.det(J))
            out.append(row); print(case,N,j*dt,row['rho'],row['particle_rho'],row['material_stretches'],flush=True)
        if j==steps:break
        a=rhs(u); va,ja=particle(u,r,J)
        ua=u+.5*dt*a; ra=r+.5*dt*va; Ja=J+.5*dt*ja; bb=rhs(ua); vb,jb=particle(ua,ra,Ja)
        ub=u+.5*dt*bb; rb=r+.5*dt*vb; Jb=J+.5*dt*jb; c=rhs(ub); vc,jc=particle(ub,rb,Jb)
        uc=u+dt*c; rc=r+dt*vc; Jc=J+dt*jc; d=rhs(uc); vd,jd=particle(uc,rc,Jc)
        u+=dt/6*(a+2*bb+2*c+d);r+=dt/6*(va+2*vb+2*vc+vd);J+=dt/6*(ja+2*jb+2*jc+jd)
    return json.loads(json.dumps(dict(case=case,N=N,PN=PN,K=K,nu=nu,dt=dt,T=T,reference_N=ref,amplitude_scale=float(scale),rows=out),default=enc))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--N',type=int);p.add_argument('--dt',type=float);p.add_argument('--T',type=float,default=.2);p.add_argument('--case');p.add_argument('--out');a=p.parse_args();json.dump(run(a.N,a.dt,a.T,a.case),open(a.out,'w'),indent=2)
