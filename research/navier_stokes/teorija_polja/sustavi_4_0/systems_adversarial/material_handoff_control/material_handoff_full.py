import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft,optimize
import argparse,json,time

def run(N,dt,T,case,nu=.02,sample=.005,peak0=5.,qorder=4,halfwidth=.25):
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
    from scipy.ndimage import maximum_filter,map_coordinates
    from scipy.special import spherical_jn
    from numpy.polynomial.legendre import leggauss
    dx=2*np.pi/PN; eye=np.eye(3)
    rgrid=np.sqrt(pk2)*.75
    far=np.ones_like(rgrid); nz=rgrid>0;far[nz]=3*spherical_jn(1,rgrid[nz])/rgrid[nz]
    active=mask.ravel();kv=k.reshape(3,-1)[:,active]
    coeff=lambda a:a.reshape(a.shape[:-3]+(-1,))[...,active]
    def getpeaks(u,centers=None):
        wh=1j*np.cross(k,u,axis=0); dwh=1j*np.cross(k,rhs(u),axis=0)
        W,WT=map(coeff,[wh,dwh]); U=coeff(u)
        def val(c,ph):return (c@ph).real
        def grd(c,ph):return (c@(1j*kv*ph).T).real
        def peak(x):
            def obj(z):
                ph=np.exp(1j*(z@kv)); ww=val(W,ph); gg=grd(W,ph)
                return -ww@ww,-2*gg.T@ww
            z=optimize.minimize(obj,x,method='BFGS',jac=True,options={'gtol':1e-10,'maxiter':45}).x
            ph=np.exp(1j*(z@kv));ww=val(W,ph);wd=val(WT,ph);gg=grd(W,ph);gdt=grd(WT,ph)
            hw=np.array([[val(W,-kv[i]*kv[j]*ph) for j in range(3)] for i in range(3)])
            mh=2*(gg.T@gg+np.einsum('ijk,k->ij',hw,ww));mm=ww@ww
            vel=-np.linalg.solve(mh,2*(gg.T@wd+gdt.T@ww))
            return dict(x=z.tolist(),rho=float(np.sqrt(mm)),vel=vel.tolist(),curv=np.linalg.eigvalsh(-mh/(2*mm)).tolist())
        if centers is None:
            m=np.sum(pI(up(wh))**2,axis=0); inds=np.argwhere(m==maximum_filter(m,size=3,mode='wrap')); ids=sorted(inds,key=lambda idx:m[tuple(idx)],reverse=True)
            out=[]
            for idx in ids:
                z=peak(dx*idx)
                if all(np.linalg.norm((np.asarray(z['x'])-p['x']+np.pi)%(2*np.pi)-np.pi)>.45 for p in out):out.append(z)
                if len(out)==3:break
            assert len(out)==3
            return out
        return [peak(z) for z in centers]
    peaks=getpeaks(u); centers=np.array([p['x'] for p in peaks]); centers0=centers.copy()
    # material cubes, initial Gaussian quadrature, volume and six faces
    p,wg=leggauss(qorder); p=p*halfwidth;wg=wg*halfwidth
    vg=np.array(np.meshgrid(p,p,p,indexing='ij')).reshape(3,-1).T
    vw=np.prod(np.array(np.meshgrid(wg,wg,wg,indexing='ij')),axis=0).ravel()
    xy=np.array(np.meshgrid(p,p,indexing='ij')).reshape(2,-1).T; fw=np.prod(np.array(np.meshgrid(wg,wg,indexing='ij')),axis=0).ravel()
    faces=[];normals=[];fws=[]
    for j in range(3):
      for s in (-1,1):
        ss=np.zeros((len(fw),3));ss[:,j]=s*halfwidth;ss[:,[a for a in range(3) if a!=j]]=xy
        faces.append(ss);normals.append(np.tile(s*eye[j],(len(fw),1)));fws.append(fw)
    fg=np.concatenate(faces);normal=np.concatenate(normals);fw=np.concatenate(fws)
    refpts=np.concatenate([vg,fg]);nv=len(vg);nq=len(refpts)
    assert min(np.max(abs((centers[i]-centers[j]+np.pi)%(2*np.pi)-np.pi)) for i in range(3) for j in range(i))>2*halfwidth,'overlap'
    pos=(centers[:,None,:]+refpts[None,:,:]).reshape(-1,3)
    J=np.tile(eye,(len(pos),1,1))
    mat=lambda a:np.moveaxis(a,(0,1),(-2,-1))
    vec=lambda a:np.moveaxis(a,0,-1)
    dot=lambda a,b:np.sum(a*b,axis=-1)
    mv=lambda a,b:np.einsum('...ij,...j->...i',a,b)
    sym=lambda a:(a+a.swapaxes(-1,-2))*.5
    def grad(a):return mat(np.array([[pI(1j*pk[j]*a[i]) for j in range(3)] for i in range(3)]))
    def interp(arr,x,order=3):
        co=((x%(2*np.pi))/dx).T; trailing=arr.shape[3:]
        if not trailing:return map_coordinates(arr,co,order=order,mode='grid-wrap')
        return np.stack([map_coordinates(arr[(slice(None),)*3+i],co,order=order,mode='grid-wrap') for i in np.ndindex(trailing)],axis=-1).reshape((len(x),)+trailing)
    def stage(u,x,J):
        upu=up(u); vel=interp(vec(pI(upu)),x); A=interp(grad(upu),x)
        return rhs(u),vel,np.einsum('...ij,...jk->...ik',A,J)
    def diag(u,t,x,J,peaks):
        U=up(u); wh=1j*np.cross(k,u,axis=0); W=up(wh);du=up(rhs(u))
        v=vec(pI(U));w=vec(pI(W));A=grad(U);S=sym(A);Gw=grad(W)
        pp=phat(u);H=mat(np.array([[pI(-pk[i]*pk[j]*pp) for j in range(3)] for i in range(3)]))
        Hf=mat(np.array([[pI(-pk[i]*pk[j]*pp*far) for j in range(3)] for i in range(3)]))
        dl=nu*vec(pI(-pk2*W)); DS=nu*sym(grad(-pk2*U))
        rh=du+pF(np.moveaxis(mv(A,v),-1,0))+1j*pk*pp+nu*pk2*U
        ew=vec(pI(1j*np.cross(pk,rh,axis=0)));eS=sym(grad(rh))
        # Same pressure and velocity, material and translating observation cubes.
        obsx=(np.array([p['x'] for p in peaks])[:,None,:]+refpts[None,:,:]).reshape(-1,3)
        xx=np.concatenate([x,obsx]); vals=[interp(f,xx) for f in [v,w,A,Gw,H,Hf,dl,DS,ew,eS,pI(pp),vec(pI(rh))]]
        v,w,A,Gw,H,Hf,dl,DS,ew,eS,pval,eu=vals;S=sym(A);O=(A-A.swapaxes(-1,-2))*.5
        m=dot(w,w);rho=np.sqrt(m);xi=w/rho[:,None];Sxi=mv(S,xi);alpha=dot(xi,Sxi);b=Sxi-alpha[:,None]*xi
        perp=lambda z:z-dot(xi,z)[:,None]*xi
        d=perp(dl)/rho[:,None];e=perp(ew)/rho[:,None]
        Gmat=-(S@S+O@O);Hn=H-Hf
        # exact material alpha and half-turning-square derivatives in the
        # projected field; no frozen axes; actual projection residual retained.
        asrc={'geometry':2*dot(b,b)+dot(xi,mv(Gmat,xi)),'p_near':-dot(xi,mv(Hn,xi)),'p_far':-dot(xi,mv(Hf,xi)),
              'visc_strain':dot(xi,mv(DS,xi)),'visc_turn':2*dot(b,d),'projection':dot(xi,mv(eS,xi))+2*dot(b,e)}
        turn=lambda z:mv(S-alpha[:,None,None]*eye,z)
        bsrc={'geometry':dot(b,mv(Gmat,xi)+turn(b)),'p_near':-dot(b,mv(Hn,xi)),'p_far':-dot(b,mv(Hf,xi)),
              'visc_strain':dot(b,mv(DS,xi)),'visc_turn':dot(b,turn(d)),'projection':dot(b,mv(eS,xi)+turn(e))}
        P=m*alpha;vis_d=dot(w,dl);vis_loss=-nu*np.sum(Gw*Gw,axis=(-2,-1));projW=dot(w,ew);gm=np.einsum('...ji,...j->...i',Gw,w)
        results=[]
        for mode in range(2):
          for j in range(3):
            idx=mode*3*nq+j*nq; iv=np.arange(idx,idx+nv); ib=np.arange(idx+nv,idx+nq)
            JJ=J[j*nq:(j+1)*nq]; JJ=JJ if mode==0 else np.tile(eye,(nq,1,1))
            cof=np.linalg.det(JJ[nv:])[:,None,None]*np.linalg.inv(JJ[nv:]).transpose(0,2,1)
            area=mv(cof,normal); weight=vw
            mean=lambda a:float(np.sum(weight*a[iv])/weight.sum())
            face=lambda a:float(np.sum(fw*a)/weight.sum())
            difflux=nu*face(dot(gm[ib],area));relvn=np.zeros(len(ib)) if mode==0 else dot(np.array(peaks[j]['vel'])-v[ib],area);relflux=face(relvn*m[ib]/2)
            alphaflux=face(relvn*alpha[ib]); turnflux=face(relvn*dot(b[ib],b[ib])/2)
            ke=dot(v,v)/2;pressure_k=-face(pval[ib]*dot(v[ib],area));visc_k_loss=-nu*mean(np.sum(A*A,axis=(-2,-1)));visc_k_flux=nu*face(dot(np.einsum('...ji,...j->...i',A[ib],v[ib]),area));proj_k=mean(dot(v,eu));rel_k=face(relvn*ke[ib]);
            result=dict(mode='material' if mode==0 else 'moving',j=j,rho_rms=float(np.sqrt(mean(m))),Zmean=.5*mean(m),alpha=mean(alpha),b2=mean(dot(b,b)),P=mean(P),visc_loss=mean(vis_loss),diffusion_flux=difflux,visc_direct=mean(vis_d),projection=mean(projW),relative_flux=relflux,
                  diffusion_res=mean(vis_d)-mean(vis_loss)-difflux,Z_rhs=mean(P)+mean(vis_d)+mean(projW)+relflux,
                  alpha_src={k:mean(a) for k,a in asrc.items()},turn_src={k:mean(a) for k,a in bsrc.items()},minrho=float(rho[iv].min()),deterr=float(np.max(abs(np.linalg.det(JJ)-1))))
            result['alpha_rhs']=sum(result['alpha_src'].values())+alphaflux;result['turn_rhs']=sum(result['turn_src'].values())+turnflux;result.update(alpha_flux=alphaflux,turn_flux=turnflux,Kmean=mean(ke),K_pressure_flux=pressure_k,K_visc_loss=visc_k_loss,K_visc_flux=visc_k_flux,K_projection=proj_k,K_relative_flux=rel_k,K_rhs=pressure_k+visc_k_loss+visc_k_flux+proj_k+rel_k,div_face=face(dot(v[ib],area)));results.append(result)
        return dict(t=t,peaks=peaks,groups=results,globalZ=float(np.sum(abs(wh)**2)/2))
    steps=round(T/dt);stride=round(sample/dt);rows=[]
    for j in range(steps+1):
      if j%stride==0 or j==steps:
        if j:peaks=getpeaks(u,centers);centers=np.array([p['x'] for p in peaks])
        row=diag(u,j*dt,pos,J,peaks);rows.append(row)
        print(N,qorder,j*dt,[round(p['rho'],6) for p in peaks],[(round(g['alpha'],5),round(g['alpha_src']['p_far'],5)) for g in row['groups'][:3]],max(g['deterr'] for g in row['groups']),flush=True)
      if j==steps:break
      a,b,c=stage(u,pos,J);a2,b2,c2=stage(u+dt*a/2,pos+dt*b/2,J+dt*c/2);a3,b3,c3=stage(u+dt*a2/2,pos+dt*b2/2,J+dt*c2/2);a4,b4,c4=stage(u+dt*a3,pos+dt*b3,J+dt*c3);u+=dt*(a+2*a2+2*a3+a4)/6;pos+=dt*(b+2*b2+2*b3+b4)/6;J+=dt*(c+2*c2+2*c3+c4)/6
    return dict(N=N,PN=PN,dt=dt,T=T,qorder=qorder,halfwidth=halfwidth,centers0=centers0.tolist(),rows=rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--N',type=int);p.add_argument('--dt',type=float);p.add_argument('--T',type=float,default=.2);p.add_argument('--case',default='irregular');p.add_argument('--out');p.add_argument('--sample',type=float,default=.005);p.add_argument('--qorder',type=int,default=4);p.add_argument('--halfwidth',type=float,default=.25);a=p.parse_args();json.dump(run(a.N,a.dt,a.T,a.case,sample=a.sample,qorder=a.qorder,halfwidth=a.halfwidth),open(a.out,'w'),indent=2)

