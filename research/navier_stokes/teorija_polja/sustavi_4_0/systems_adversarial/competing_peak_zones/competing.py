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
    from scipy.ndimage import maximum_filter
    dx=2*np.pi/PN
    xyz=np.moveaxis(np.array(np.meshgrid(*([dx*np.arange(PN)]*3),indexing='ij')),0,-1)
    ws=[.55,.75,1.0]; centers=None
    def diag(u,t):
        nonlocal centers
        vec=lambda a:np.moveaxis(a,0,-1)
        mat=lambda a:np.moveaxis(a,(0,1),(-2,-1))
        dot=lambda a,b:np.einsum('...i,...i->...',a,b)
        mv=lambda A,b:np.einsum('...ij,...j->...i',A,b)
        grad=lambda a:mat(np.array([[pI(1j*pk[j]*a[i]) for j in range(3)] for i in range(3)]))
        sym=lambda A:(A+A.swapaxes(-1,-2))*.5
        uP=up(u); wh=1j*np.cross(k,u,axis=0); wp=up(wh); du=rhs(u); duP=up(du); dwh=1j*np.cross(k,du,axis=0)
        ddu=proj(F(np.cross(I(du),I(wh),axis=0)+np.cross(I(u),I(dwh),axis=0)))-nu*k2*du
        ddwh=1j*np.cross(k,ddu,axis=0)
        v=vec(pI(uP)); w=vec(pI(wp)); A=grad(uP); S=sym(A); Gw=grad(wp)
        p=phat(u); H=mat(np.array([[pI(-pk[i]*pk[j]*p) for j in range(3)] for i in range(3)]))
        d=nu*vec(pI(-pk2*wp)); D=nu*sym(grad(-pk2*uP))
        rh=duP+pF(np.moveaxis(mv(A,v),-1,0))+1j*pk*p+nu*pk2*uP
        rS=sym(grad(rh)); rw=vec(pI(1j*np.cross(pk,rh,axis=0)))
        Fv=mv(S,w); m=dot(w,w); P=dot(w,Fv); Q=dot(Fv,Fv)
        wm=dot(w,d); wR=dot(w,rw)
        psrc={'self_Q':Q,'pressure':-dot(w,mv(H,w)),'visc_strain':dot(w,mv(D,w)),'visc_vortex':2*dot(Fv,d),'projection':2*dot(Fv,rw)+dot(w,mv(rS,w))}
        materialP=sum(psrc.values()); dwp=up(dwh); wt=vec(pI(dwp)); St=sym(grad(duP)); Pt=2*dot(Fv,wt)+dot(w,mv(St,w))
        mt=2*dot(w,wt); gm2=np.einsum('...ji,...j->...i',Gw,w); materialm=2*(P+wm+wR)
        prod_closure=float(np.max(abs(materialm-mt-2*dot(v,gm2))))
        # Local maxima of the SAME polynomial field, without resetting labels.
        coeff=lambda a:a.reshape(a.shape[:-3]+(-1,))[...,active]
        U,W,WT,WTT=map(coeff,[u,wh,dwh,ddwh])
        def val(c,ph): return (c@ph).real
        def grd(c,ph): return (c@(1j*kv*ph).T).real
        def peak(x):
            def obj(z):
                ph=np.exp(1j*(z@kv)); ww=val(W,ph); gg=grd(W,ph)
                return -ww@ww,-2*gg.T@ww
            z=optimize.minimize(obj,x,method='BFGS',jac=True,options={'gtol':1e-10,'maxiter':45}).x
            ph=np.exp(1j*(z@kv));ww=val(W,ph); wd=val(WT,ph);gg=grd(W,ph);gdt=grd(WT,ph)
            hw=np.array([[val(W,-kv[i]*kv[j]*ph) for j in range(3)] for i in range(3)])
            mh=2*(gg.T@gg+np.einsum('ijk,k->ij',hw,ww)); mm=ww@ww
            gradmt=2*(gg.T@wd+gdt.T@ww)
            Kcur=-mh/(2*mm); lam,Ev=np.linalg.eigh(Kcur)
            uv=val(U,ph); crit=2*gg.T@ww
            if lam[0]<=1e-8: raise ValueError(f'FAILED: degenerate/not max at {t} curvature {lam}')
            vel=-np.linalg.solve(mh,gradmt); rel=vel-uv
            hgrad=gradmt/(2*mm)-Kcur@uv
            # At exact maximum, hgrad = grad(D_t log rho); Kcur rel = hgrad.
            proj=Ev.T@rel; migration=lam*proj*proj
            wtt=val(WTT,ph); ytt=(wd@wd+ww@wtt)/mm-2*(ww@wd/mm)**2
            # At the critical point, grad(partial_t log rho)=Kcur*vel.
            acceleration=ytt+vel@Kcur@vel
            material_acceleration=ytt+2*uv@Kcur@vel-uv@Kcur@uv
            return dict(x=z.tolist(),rho=float(np.sqrt(mm)),lograte=float(ww@wd/mm),curvature=lam.tolist(),velocity=vel.tolist(),fluid_velocity=uv.tolist(),relative=rel.tolist(),migration_axes=migration.tolist(),migration=float(sum(migration)),peak_log_acceleration=float(acceleration),material_log_acceleration=float(material_acceleration),acceleration_closure=float(acceleration-material_acceleration-sum(migration)),gradlog=float(np.linalg.norm(crit)/(2*mm)),velocity_equation=float(np.linalg.norm(Kcur@rel-hgrad)))
        dist=lambda a,b:np.linalg.norm((np.asarray(a)-b+np.pi)%(2*np.pi)-np.pi)
        if centers is None:
            inds=np.argwhere(m==maximum_filter(m,size=3,mode='wrap')); ids=sorted(inds,key=lambda idx:m[tuple(idx)],reverse=True)
            peaks=[]
            for idx in ids:
                z=peak(dx*idx)
                if all(dist(z['x'],a['x'])>.45 for a in peaks):peaks.append(z)
                if len(peaks)==3:break
            if len(peaks)<3:raise ValueError('less than 3 distinct local peaks')
            centers=[np.array(z['x']) for z in peaks]
        else:
            peaks=[peak(z) for z in centers]
            centers=[np.array(z['x']) for z in peaks]
        sep=min(dist(peaks[i]['x'],peaks[j]['x']) for i in range(3) for j in range(i+1,3))
        if sep<.2:raise ValueError(f'FAILED: distinct branches merge t={t}')
        winner=peak(dx*np.array(np.unravel_index(m.argmax(),m.shape)))
        # Spatial masks around the TWO fixed initial leading branch labels, not the instantaneous winner.
        ans=[]
        for ell in ws:
            def maskat(z):
                dif=xyz-np.asarray(z['x']); a=np.exp(np.sum(np.cos(dif)-1,axis=-1)/ell**2)
                ga=-a[...,None]*np.sin(dif)/ell**2
                tpart=-dot(ga,np.array(z['velocity']))
                apart=dot(ga,v)
                return a,ga,tpart,apart
            a,ga,ta,aa=maskat(peaks[0]); b,gb,tb,ab=maskat(peaks[1])
            chi=[a*(1-b),b*(1-a),a*b,(1-a)*(1-b)]
            gc=[ga*(1-b)[...,None]-gb*a[...,None],gb*(1-a)[...,None]-ga*b[...,None],ga*b[...,None]+gb*a[...,None],-ga*(1-b)[...,None]-gb*(1-a)[...,None]]
            def deriv(da,db):return [da*(1-b)-a*db,db*(1-a)-b*da,da*b+a*db,-da*(1-b)-(1-a)*db]
            chi_t=deriv(ta,tb); chi_adv=deriv(aa,ab)
            zs=[]
            for W,gW,dW_t,dW_a in zip(chi,gc,chi_t,chi_adv):
                z={'Z':float(np.mean(W*m/2)),'P':float(np.mean(W*P)),'volume':float(W.mean())}
                z['Z_production']=float(np.mean(W*P))
                z['Z_visc_loss']=-nu*float(np.mean(W*np.sum(Gw*Gw,axis=(-2,-1))))
                z['Z_visc_flux']=-nu*float(np.mean(dot(gW,gm2)))
                z['Z_galerkin']=float(np.mean(W*wR))
                z['Z_advection']=float(np.mean(dW_a*m/2))
                z['Z_mask_motion']=float(np.mean(dW_t*m/2))
                z['Z_eulerian_derivative']=float(np.mean(W*mt/2+dW_t*m/2))
                z['Z_balance']=sum(z[key] for key in ['Z_production','Z_visc_loss','Z_visc_flux','Z_galerkin','Z_advection','Z_mask_motion'])-z['Z_eulerian_derivative']
                z.update({'P_'+key:float(np.mean(W*val)) for key,val in psrc.items()})
                z['P_advection']=float(np.mean(dW_a*P));z['P_mask_motion']=float(np.mean(dW_t*P))
                z['P_eulerian_derivative']=float(np.mean(W*Pt+dW_t*P))
                z['P_balance']=sum(z['P_'+key] for key in psrc)+z['P_advection']+z['P_mask_motion']-z['P_eulerian_derivative']
                zs.append(z)
            ans.append(dict(ell=ell,zones=zs,cancellation={key:sum(z[key] for z in zs) for key in ['Z_visc_flux','Z_advection','Z_mask_motion','P_advection','P_mask_motion']}))
        return dict(t=t,peaks=peaks,min_separation=float(sep),grid_seed=winner,gridmax=float(np.sqrt(m.max())),grid_seed_label=int(np.argmin([dist(a['x'],winner['x']) for a in peaks])),candidate_winner=int(np.argmax([p['rho'] for p in peaks])),m_material_closure=prod_closure,masks=ans)
    out=[];steps=round(T/dt);stride=round(sample/dt)
    for j in range(steps+1):
        if j%stride==0 or j==steps:
            row=diag(u,j*dt);out.append(row); print(case,N,j*dt,[round(z['rho'],6) for z in row['peaks']],row['candidate_winner'],round(row['min_separation'],3),max(abs(z['Z_balance']) for m in row['masks'] for z in m['zones']),flush=True)
        if j==steps:break
        a=rhs(u);bb=rhs(u+.5*dt*a);c=rhs(u+.5*dt*bb);d=rhs(u+dt*c);u+=dt/6*(a+2*bb+2*c+d)
    return dict(case=case,N=N,PN=PN,K=K,nu=nu,dt=dt,T=T,rows=out)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--N',type=int);p.add_argument('--dt',type=float);p.add_argument('--T',type=float,default=.2);p.add_argument('--case',default='irregular');p.add_argument('--out');p.add_argument('--sample',type=float,default=.01);a=p.parse_args();json.dump(run(a.N,a.dt,a.T,a.case,sample=a.sample),open(a.out,'w'),indent=2)
