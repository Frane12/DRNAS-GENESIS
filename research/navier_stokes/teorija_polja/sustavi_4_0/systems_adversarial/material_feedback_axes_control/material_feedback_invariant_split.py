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
        dl=nu*vec(pI(-pk2*W)); VA=nu*grad(-pk2*U); DS=sym(VA)
        rh=du+pF(np.moveaxis(mv(A,v),-1,0))+1j*pk*pp+nu*pk2*U
        ew=vec(pI(1j*np.cross(pk,rh,axis=0)));EA=grad(rh);eS=sym(EA)
        # Same pressure and velocity, material and translating observation cubes.
        obsx=(np.array([p['x'] for p in peaks])[:,None,:]+refpts[None,:,:]).reshape(-1,3)
        xx=np.concatenate([x,obsx]); vals=[interp(f,xx) for f in [v,w,A,Gw,H,Hf,dl,DS,ew,eS,pI(pp),vec(pI(rh)),VA,EA]]
        v,w,A,Gw,H,Hf,dl,DS,ew,eS,pval,eu,VA,EA=vals;S=sym(A);O=(A-A.swapaxes(-1,-2))*.5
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
        # Pointwise normalized feedback, where rho>0, same material samples.
        q=np.einsum('...ij,...ji->...',A,A); beta=q/rho; osc=alpha**2+(2/9)*beta**2
        Hdev=H-np.trace(H,axis1=-2,axis2=-1)[:,None,None]*eye/3
        Sdev=S-np.trace(S,axis1=-2,axis2=-1)[:,None,None]*eye/3
        alpha_dev=-dot(xi,mv(Hdev,xi)); alpha_trace=-np.trace(H,axis1=-2,axis2=-1)/3-q/3
        ug=asrc['geometry']; uv=asrc['visc_strain']+asrc['visc_turn']; ue=asrc['projection']
        rqg=-2*np.einsum('...ij,...ji->...',S@S,S);rqh=-2*np.sum(S*Hdev,axis=(-2,-1));rqv=2*np.einsum('...ij,...ji->...',A,VA);rqe=2*np.einsum('...ij,...ji->...',A,EA)
        qdot=-2*np.einsum('...ij,...ji->...',A@A,A)-2*np.einsum('...ij,...ji->...',A,H)+rqv+rqe
        rqerr=qdot+1.5*m*alpha-(rqg+rqh+rqv+rqe)
        gvis=dot(xi,dl)/rho;gerr=dot(xi,ew)/rho;g=alpha+gvis+gerr
        osc_rhs=2*alpha*sum(asrc.values())+(4/9)*beta*(qdot/rho-g*beta)
        T=2*alpha[:,None,None]*(xi[:,:,None]*xi[:,None,:]-eye/3)+(8/9)*(q/m)[:,None,None]*Sdev
        pha=2*alpha*alpha_dev;phq=(4/9)*beta*rqh/rho;ph=-np.sum(T*Hdev,axis=(-2,-1))
        rn=np.sqrt(np.sum(T*T,axis=(-2,-1)));sn=2*abs(alpha)*np.sqrt(2/3)+(8/9)*abs(q/m)*np.sqrt(np.sum(Sdev*Sdev,axis=(-2,-1)))
        damp=(4/9)*g*beta**2
        ores={'geometry':2*alpha*ug+(4/9)*beta*rqg/rho,'pressure_joint':ph,'viscosity':2*alpha*uv+(4/9)*beta*rqv/rho,'projection':2*alpha*ue+(4/9)*beta*rqe/rho,'trace_kinematic_defect':2*alpha*alpha_trace+(4/9)*beta*rqerr/rho}
        ores['pressure_rounding_defect']=pha+phq-ph;res_total=sum(ores.values());orc=res_total-damp
        # All three axes, including each off-diagonal contraction.
        phaxes=-T*Hdev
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
            grow=g>0;rot=q<0
            result['oscillator']=dict(E=mean(osc),alpha2=mean(alpha**2),beta2=mean(beta**2),q=mean(q),g=mean(g),rhs=mean(osc_rhs),damping=mean(damp),damping_stretch=mean((4/9)*alpha*beta**2),damping_visc=mean((4/9)*gvis*beta**2),damping_projection=mean((4/9)*gerr*beta**2),residual={key:mean(val) for key,val in ores.items()},damping_growing=mean(np.where(grow,damp,0)),damping_shrinking=mean(np.where(~grow,damp,0)),residual_growing=mean(np.where(grow,res_total,0)),positive_residual_growing=mean(np.where(grow,np.maximum(res_total,0),0)),negative_residual_growing=mean(np.where(grow,np.minimum(res_total,0),0)),growing_fraction=mean(grow),rotation_dominant_fraction=mean(rot),joint_pressure_abs=mean(abs(ph)),separate_pressure_abs=mean(abs(pha)+abs(phq)),pressure_axial=mean(pha),pressure_q=mean(phq),tensor_norm=mean(rn),tensor_triangle=mean(sn),pointwise_identity_max=float(np.max(abs(orc[iv]-osc_rhs[iv]))),pressure_tensor_identity_max=float(np.max(abs(ph[iv]-pha[iv]-phq[iv]))),pressure_axes=[[mean(phaxes[:,i,j]) for j in range(3)] for i in range(3)],relative_flux=face(relvn*osc[ib]))
            result['alpha_rhs']=sum(result['alpha_src'].values())+alphaflux;result['turn_rhs']=sum(result['turn_src'].values())+turnflux;result.update(alpha_flux=alphaflux,turn_flux=turnflux,Kmean=mean(ke),K_pressure_flux=pressure_k,K_visc_loss=visc_k_loss,K_visc_flux=visc_k_flux,K_projection=proj_k,K_relative_flux=rel_k,K_rhs=pressure_k+visc_k_loss+visc_k_flux+proj_k+rel_k,div_face=face(dot(v[ib],area)));results.append(result)
        return dict(t=t,peaks=peaks,groups=results,globalZ=float(np.sum(abs(wh)**2)/2))
    # All-domain degree-seven quadrature, strictly larger than seven times the active band.
    # Time derivative uses the same Galerkin velocity RHS. Finite unprojected e retained.
    HN=fft.next_fast_len(8*K+1); hn=np.rint(fft.fftfreq(HN)*HN).astype(int); hk=np.array(np.meshgrid(hn,hn,hn,indexing='ij'));hk2=np.sum(hk*hk,axis=0);hinv=np.zeros_like(hk2,dtype=float);hinv[hk2>0]=1/hk2[hk2>0];hx=n[ox]%HN
    def hu(a):
        out=np.zeros(a.shape[:-3]+(HN,HN,HN),complex);out[...,hx[:,None,None],hx[None,:,None],hx[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return out
    def hi(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*HN**3
    def hf(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/HN**3
    def hg(a):return mat(np.array([[hi(1j*hk[j]*a[i]) for j in range(3)] for i in range(3)]))
    def curlA(A):return np.stack([A[...,2,1]-A[...,1,2],A[...,0,2]-A[...,2,0],A[...,1,0]-A[...,0,1]],axis=-1)
    def avg(a):return np.mean(a,axis=(0,1,2)).tolist()
    def global_poly(u):
        U=hu(u);Ut=hu(rhs(u));A=hg(U);At=hg(Ut);v=vec(hi(U));w=curlA(A);wt=curlA(At);S=sym(A);St=sym(At);m=dot(w,w);P=dot(w,mv(S,w));q=np.einsum('...ij,...ji->...',A,A)
        ph=hf(q)*hinv;H=mat(np.array([[hi(-hk[i]*hk[j]*ph) for j in range(3)] for i in range(3)]));Hdev=H+(q/3)[...,None,None]*eye
        va=nu*hg(-hk2*U);ewhat=Ut+hf(np.moveaxis(mv(A,v),-1,0))+1j*hk*ph+nu*hk2*U;ea=hg(ewhat);dw=curlA(va);ew=curlA(ea);Sw=mv(S,w)
        # Axis-wise exact contractions; all i,j included, no selected alignment.
        Rp={'geometry':Sw**2,'pressure':-w*mv(Hdev,w),'viscosity':w*mv(sym(va),w)+2*dw*Sw,'projection':w*mv(sym(ea),w)+2*ew*Sw}
        Rq={'geometry':-2*np.diagonal(S@S@S,axis1=-2,axis2=-1),'pressure':-2*np.sum(S*Hdev,axis=-1),'viscosity':2*np.einsum('...ij,...ji->...i',A,va),'projection':2*np.einsum('...ij,...ji->...i',A,ea)}
        md={'geometry':2*w*Sw,'pressure':np.zeros_like(w),'viscosity':2*w*dw,'projection':2*w*ew}
        F=P**2+(2/9)*m*q*q; rates={j:2*P[...,None]*Rp[j]+(4/9)*(m*q)[...,None]*Rq[j]+(2/9)*(q*q)[...,None]*md[j] for j in Rp}
        phys=sum(rates.values());Pt=2*dot(wt,Sw)+dot(w,mv(St,w));qt=2*np.einsum('...ij,...ji->...',A,At);mt=2*dot(w,wt);Ft=2*P*Pt+(2/9)*(q*q*mt+2*m*q*qt)
        # Exact periodic integral of transport is zero. Compare Eulerian derivative
        # of degree-six polynomial to material full physics of degree <=7K on this grid.
        ax={key:avg(val) for key,val in rates.items()};R={key:float(np.sum(val)) for key,val in ax.items()}
        press1=-2*P[...,None,None]*w[..., :,None]*w[...,None,:]*Hdev;press2=-(8/9)*(m*q)[...,None,None]*S*Hdev;press=press1+press2
        # Invariant axial/perpendicular split of the same joint Hessian response.
        sa=np.sum(S*S,axis=(-2,-1));alpha=np.divide(P,m,out=np.zeros_like(P),where=m>0);omegaH=dot(w,mv(Hdev,w));SH=np.sum(S*Hdev,axis=(-2,-1))
        axial=-(4/3)*alpha*(m+sa)*omegaH;perp=-(8/9)*m*q*SH+(4/3)*q*alpha*omegaH
        invariant_split={'axial':float(axial.mean()),'perpendicular':float(perp.mean()),'sum':float((axial+perp).mean()),'direct':float(press.sum(axis=(-2,-1)).mean()),'pointwise_max_error':float(np.max(abs(axial+perp-press.sum(axis=(-2,-1))))),'q_negative_axial_offset_bound_max':float(np.max(np.where(q<0,np.divide(-2*q,3*m,out=np.zeros_like(q),where=m>0),0)))}
        # Canonical component storage Fi=P*Pi+(2/9)*mi*q^2, Pi=wi(Sw)i.
        # Unlike arbitrary contraction splits, each Fi has its own exact material derivative.
        mi=w*w;Pi=w*Sw;Fi=P[...,None]*Pi+(2/9)*mi*q[...,None]**2
        Rp_i={'geometry':Sw**2,'pressure':-w*mv(Hdev,w),'viscosity':w*mv(sym(va),w)+dw*Sw+w*mv(S,dw),'projection':w*mv(sym(ea),w)+ew*Sw+w*mv(S,ew)}
        A3=A@A@A
        Rq_i={'geometry':-2*np.diagonal(A3,axis1=-2,axis2=-1)+1.5*Pi,'pressure':-2*np.sum(S*Hdev,axis=-1),'viscosity':np.diagonal(A@va+va@A,axis1=-2,axis2=-1),'projection':np.diagonal(A@ea+ea@A,axis1=-2,axis2=-1)}
        # A trace contribution to q_i is itself signed inter-axis exchange; its whole trace vanishes.
        qtrace_i=(2/3)*q[...,None]*np.diagonal(S,axis1=-2,axis2=-1)
        rates_i={j:Pi*Rp_i[j].sum(axis=-1)[...,None]+P[...,None]*Rp_i[j]+(2/9)*q[...,None]**2*md[j]+(4/9)*mi*q[...,None]*Rq_i[j].sum(axis=-1)[...,None] for j in Rp_i}
        # Coupled P-q trace terms cancel only after all three coordinates are included.
        trace_exchange=(q[...,None]/3)*(m[...,None]*Pi-P[...,None]*mi)
        # At machine precision, sum(qtrace_i)=0 by incompressibility. Retain the finite residual.
        trace_exchange+=(4/9)*mi*q[...,None]*qtrace_i.sum(axis=-1)[...,None]
        rates_i['trace_exchange']=trace_exchange
        Pi_t=wt*Sw+w*(mv(St,w)+mv(S,wt));mi_t=2*w*wt;qi_t=np.diagonal(A@At+At@A,axis1=-2,axis2=-1)
        Fi_t=Pi*Pt[...,None]+P[...,None]*Pi_t+(2/9)*(q[...,None]**2*mi_t+2*mi*q[...,None]*qt[...,None])
        canonical_mean=avg(sum(rates_i.values()));canonical_direct=avg(Fi_t)
        # q_i itself is a local component contraction; its true material derivative retains isotropic redistribution.
        q_i=np.diagonal(A@A,axis1=-2,axis2=-1);q_i_rates={j:avg(Rq_i[j]-(1.5*Pi if j=='geometry' else 0)+(qtrace_i if j=='pressure' else 0))for j in Rq_i}
        # Axis Pi and mi genuine derivative sums; check separately as independent controls.
        Pi_phys=sum(Rp_i.values())+mi*q[...,None]/3;mi_phys=sum(md.values());qi_phys=sum(Rq_i.values())-1.5*Pi+qtrace_i
        # Coordinate-free symmetric tensor whose diagonal is the three actual Fi.
        # Weighted contractions evaluated directly, without retaining full tensor grid.
        Wsize=m.size
        def wsym(weight,x,y):
            R=np.einsum('n,ni,nj->ij',weight.ravel(),x.reshape(-1,3),y.reshape(-1,3),optimize=True)/Wsize
            return (R+R.T)/2
        Ftensor=wsym(P,w,Sw)+(2/9)*wsym(q*q,w,w)
        O=(A-A.swapaxes(-1,-2))*.5
        dws={'geometry':Sw,'pressure':np.zeros_like(w),'viscosity':dw,'projection':ew}
        dSws={'geometry':mv(-(S@S+O@O),w)+mv(S,Sw),'pressure':-mv(Hdev,w),'viscosity':mv(sym(va),w)+mv(S,dw),'projection':mv(sym(ea),w)+mv(S,ew)}
        tensor_rates={}
        for name in Rp_i:
          tensor_rates[name]=wsym(Rp_i[name].sum(axis=-1),w,Sw)+wsym(P,dws[name],Sw)+wsym(P,w,dSws[name])+(4/9)*wsym(q*Rq_i[name].sum(axis=-1),w,w)+(4/9)*wsym(q*q,w,dws[name])
        Ctrace=(wsym(m*q,w,Sw)-wsym(P*q,w,w))/3+(4/9)*wsym(q*qtrace_i.sum(axis=-1),w,w)
        tensor_rates['trace_exchange']=Ctrace
        dSwt=mv(St,w)+mv(S,wt);Ft_euler=wsym(Pt,w,Sw)+wsym(P,wt,Sw)+wsym(P,w,dSwt)+(4/9)*wsym(q*qt,w,w)+(4/9)*wsym(q*q,w,wt)
        Ft_rhs=sum(tensor_rates.values());Cidentity=wsym(m*q/3,w,Sw)-wsym(P*q/3,w,w)
        return dict(invariant_pressure_split=invariant_split,Ftensor=Ftensor.tolist(),Ftensor_rates={k:v.tolist()for k,v in tensor_rates.items()},Ftensor_euler=Ft_euler.tolist(),Ftensor_closure=(Ft_euler-Ft_rhs).tolist(),trace_exchange_tensor=Ctrace.tolist(),trace_exchange_tensor_trace=float(np.trace(Ctrace)),trace_exchange_formula_closure=float(np.max(abs(Ctrace-Cidentity))),tensor_diagonal_closure=float(np.max(abs(np.diag(Ftensor)-np.array(avg(Fi))))),canonical_F_axes=avg(Fi),canonical_F_axis_rates={k:avg(v)for k,v in rates_i.items()},canonical_F_axis_euler=canonical_direct,canonical_F_axis_closure=(np.asarray(canonical_direct)-np.asarray(canonical_mean)).tolist(),canonical_trace_exchange_sum=float(np.sum(avg(trace_exchange))),component_q_axes=avg(q_i),component_q_axis_rates=q_i_rates,component_q_axis_closure=(np.asarray(avg(qi_t))-np.asarray(avg(qi_phys))).tolist(),component_P_axes=avg(Pi),component_P_axis_closure=(np.asarray(avg(Pi_t))-np.asarray(avg(Pi_phys))).tolist(),component_m_axes=avg(mi),component_m_axis_closure=(np.asarray(avg(mi_t))-np.asarray(avg(mi_phys))).tolist(),HN=HN,active_K=int(K),F=float(F.mean()),F_t_euler=float(Ft.mean()),F_rhs_material=float(np.sum(phys,axis=-1).mean()),spatial_closure=float(Ft.mean()-np.sum(phys,axis=-1).mean()),rates=R,rates_axes=ax,pressure_matrix=avg(press),pressure_axial_matrix=avg(press1),pressure_q_matrix=avg(press2),pressure_abs_separate=float((abs(press1.sum(axis=(-2,-1)))+abs(press2.sum(axis=(-2,-1)))).mean()),pressure_abs_joint=float(abs(press.sum(axis=(-2,-1))).mean()),trace_poisson_max=float(abs(np.trace(H,axis1=-2,axis2=-1)+q).max()),global_energy=float(np.sum(abs(u)**2)/2),globalP=float(P.mean()),globalQ=float(q.mean()),globalZ=float(m.mean()/2))
    steps=round(T/dt);stride=round(sample/dt);rows=[]
    for j in range(steps+1):
      if j%stride==0 or j==steps:
        if j:peaks=getpeaks(u,centers);centers=np.array([p['x'] for p in peaks])
        row=diag(u,j*dt,pos,J,peaks);row["full_polynomial"]=global_poly(u);rows.append(row)
        print(N,qorder,j*dt,[round(p['rho'],6) for p in peaks],[(round(g['alpha'],5),round(g['alpha_src']['p_far'],5)) for g in row['groups'][:3]],max(g['deterr'] for g in row['groups']),flush=True)
      if j==steps:break
      a,b,c=stage(u,pos,J);a2,b2,c2=stage(u+dt*a/2,pos+dt*b/2,J+dt*c/2);a3,b3,c3=stage(u+dt*a2/2,pos+dt*b2/2,J+dt*c2/2);a4,b4,c4=stage(u+dt*a3,pos+dt*b3,J+dt*c3);u+=dt*(a+2*a2+2*a3+a4)/6;pos+=dt*(b+2*b2+2*b3+b4)/6;J+=dt*(c+2*c2+2*c3+c4)/6
    return dict(N=N,PN=PN,dt=dt,T=T,qorder=qorder,halfwidth=halfwidth,centers0=centers0.tolist(),rows=rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--N',type=int);p.add_argument('--dt',type=float);p.add_argument('--T',type=float,default=.2);p.add_argument('--case',default='irregular');p.add_argument('--out');p.add_argument('--sample',type=float,default=.005);p.add_argument('--qorder',type=int,default=4);p.add_argument('--halfwidth',type=float,default=.25);a=p.parse_args();json.dump(run(a.N,a.dt,a.T,a.case,sample=a.sample,qorder=a.qorder,halfwidth=a.halfwidth),open(a.out,'w'),indent=2)


