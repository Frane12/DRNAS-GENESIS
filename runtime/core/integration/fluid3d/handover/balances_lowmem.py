"""Signed material mechanism, same full quadrature; memory-bounded tensor lifetimes."""
from observe import (np, fft, dns, need, norm, sha, json, HERE, time, sys, Path, read, save,
                     sym, mv, cross, dot, avg, safe, matrix, moment, Mesh, Stage, zones)
from pressure import wave, symbols, padded, IJ, E


def radial(g,radius=.4):
    # Displacement from kernel origin, with periodic wrap. C2 taper [R,2R].
    coords=[np.fft.fftfreq(n)*l for n,l in zip(g.shape,g.period)]
    r=np.sqrt(sum(x*x for x in np.meshgrid(*coords,indexing='ij',sparse=True)))
    y=np.clip(r/radius-1,0.,1.)
    return 1-y**3*(10+y*(-15+6*y))


def responses(g,mu,q,A,w,perp,mem):
    # T_ij is self-adjoint. Contract symmetric receiver tensors against each
    # source first. A kernel cut treats local contact and remote images once.
    inputs=[fft.rfftn(m*q) for m in mu]
    inputs.extend(fft.rfftn(h) for h in mem)
    nsrc=len(inputs)
    near=radial(g)
    channel=np.zeros((nsrc,3,2,3))
    H=np.empty_like(A)
    back=np.zeros((3,)+g.shape) if nsrc>3 else None
    qhat=fft.rfftn(q)
    for i,j,t in symbols(g):
        H[i,j]=H[j,i]=fft.irfftn(t*qhat,s=g.shape)
        short=fft.rfftn(fft.irfftn(t,s=g.shape)*near)
        scale=1 if i==j else 2
        B=-w[i]*w[j]*scale
        Q=-(A[i,j]+A[j,i])*scale
        R=-(perp[i]*w[j]+perp[j]*w[i])*scale
        # Transforming the three contracted receivers instead of the Hessian
        # columns would require nine FFTs per component, independent of sources.
        for a,F in enumerate(inputs):
            value=fft.irfftn(t*F,s=g.shape)
            close=fft.irfftn(short*F,s=g.shape)
            for k,receiver in enumerate((B,Q,R)):
                full=avg(mu,value*receiver)
                direct=avg(mu,close*receiver)
                channel[a,:,0,k]+=direct
                channel[a,:,1,k]+=full-direct
        if nsrc>3:
            # Fresh + old + remainder = q, identically on this same fluid.
            rest=fft.irfftn(t*(qhat-sum(inputs[3:])),s=g.shape)
            for k,T in enumerate((B,Q,R)):
                back[k]+=rest*T
    Hw=mv(H,w)
    total=np.array([avg(mu,-dot(w,Hw)),
                    avg(mu,-2*np.einsum('ij...,ji...->...',A,H)),
                    avg(mu,-2*dot(perp,Hw))]).T
    out=dict(links=channel[:3],sum=total,partition=norm(channel[:3].sum((0,2))-total))
    if nsrc>3:
        rest=avg(mu,back)
        out.update(history=channel[3:],remainder=rest,
                   memory_error=norm(rest+channel[3:].sum((0,2))-total),
                   record_rms=np.sqrt(np.mean(mem**2,axis=(1,2,3))))
    return H,out


def curl_field(A):
    return np.array([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])


def frame(g,state,x,nu,extra=0,links=True):
    stage=Stage(g,state[:3],nu)
    gp=padded(g,extra)
    a=stage.a
    u=gp.real(a)
    A=gp.gradient(a)
    w=curl_field(A)
    f=gp.real(state[3])
    mu,dm=zones(f)
    z=dot(w,w)/2
    s=mv(A,w)
    P=dot(w,s)
    perp=s-w*safe(P,2*z)
    q=np.einsum('ij...,ji...->...',A,A)
    p=fft.rfftn(q)
    k=wave(gp)
    q2=sum(i*i for i in k)
    q2[0,0,0]=np.inf
    p/=q2
    del q2
    if links:
        H,panel=responses(gp,mu,q,A,w,perp,gp.real(state[4:]) if len(state)>4 else [])
    else:
        H=np.empty_like(A)
        for i,j,t in symbols(gp):
            H[i,j]=H[j,i]=fft.irfftn(t*fft.rfftn(q),s=gp.shape)
        panel={}
    trH=np.trace(H,axis1=0,axis2=1)
    gradp=np.array([fft.irfftn(1j*kd*p,s=gp.shape) for kd in k])
    del p
    ut=gp.real(stage.R)
    vu=gp.real(-nu*g.q*a)
    acc=ut+mv(A,u)
    residual=acc+gradp-vu
    # Gradient of the complete discarded force, retained beyond the base cutoff.
    # Stream each derivative tensor one row at a time, accumulate contractions.
    r=np.zeros_like(w)
    gradR_u=np.zeros_like(u)
    proj_A=np.zeros(gp.shape)
    lap_u=np.zeros_like(u)
    visc_S=np.zeros(gp.shape)
    for i in range(3):
        h=fft.rfftn(residual[i])
        for j,kd in enumerate(k):
            v0=fft.irfftn(1j*kd*h,s=gp.shape)
            gradR_u[i]+=v0*u[j]
            proj_A+=w[i]*v0*w[j]
            if i!=j:
                c=3-i-j
                sign=1 if (j,i,c) in ((0,1,2),(1,2,0),(2,0,1)) else -1
                r[c]+=sign*v0
            del v0
            lapij=gp.real(-nu*g.q*a[i]*1j*g.k[j])
            lap_u[i]+=lapij*u[j]
            visc_S+=w[i]*lapij*w[j]
            del lapij
        del h
    v=gp.real(-nu*g.q*stage.w)
    Dw=s+v+r
    jerk=gp.real(stage.tangent)+mv(A,ut)+gradR_u-mv(H,u)+lap_u
    del gradR_u,lap_u
    wt=gp.real(g.curl(stage.R))
    # Symmetric contraction w^T A_t w = w^T sym(A_t) w; stream components.
    euler=2*dot(wt,s)
    for i in range(3):
        for j in range(3):
            at=gp.real(1j*stage.R[i]*g.k[j])
            euler+=w[i]*at*w[j]
            del at
    # The full signed pressure response and all production terms, no extra reserves.
    G=-dot(w,mv(H,w))
    parts=dict(geometry=avg(mu,dot(s,s)),pressure=avg(mu,G),visc_w=avg(mu,2*dot(v,s)),
        visc_S=avg(mu,visc_S),project_w=avg(mu,2*dot(r,s)),project_A=avg(mu,proj_A))
    del visc_S,proj_A
    J=cross(w,Dw)
    torque=-cross(w,mv(H,w))
    turning=-2*dot(perp,mv(H,w))
    joint=(G<0)&(turning>0)
    # A full signed channel in d|Pi_w S w|^2, not extra production.
    reaction=dict(iso=avg(mu,-trH*2*z/3),dev=avg(mu,G+trH*2*z/3),
                  turn=avg(mu,turning),torque=avg(mu,torque),J=avg(mu,J),
                  turn_identity=norm(turning-safe(2*dot(cross(w,s),torque),2*z)),
                  joint_volume=avg(mu,joint.astype(float)),joint_tilt=avg(mu,turning*joint),
                  joint_brake=avg(mu,G*joint),joint_Z=avg(mu,z*joint),
                  geometry=avg(mu,dot(perp,perp)),longitudinal=avg(mu,safe(P*P,2*z)))
    hessian_axes=np.array([[-avg(mu,w[i]*H[i,j]*w[j]) for j in range(3)] for i in range(3)])
    # Stream the vorticity gradient by component. Keep the same tensor T,
    # divergence, transport and all diffusion channels from the full grid.
    T=np.zeros((3,3));diss_Z=np.zeros(gp.shape);zcoef=np.zeros_like(w);Bu=np.zeros_like(w)
    for m in range(3):
        Bm=gp.real(1j*stage.w[m]*g.k)
        Bu[m]=dot(Bm,u)
        diss_Z+=nu*dot(Bm,Bm)
        for i in range(3):
            zcoef[i]+=Bm[i]*w[m]
            for j in range(3):
                T[i,j]+=np.mean(((A[i,j]+A[j,i])/2)*Bm[i]*Bm[j])
        del Bm
    d_err=norm(Dw-wt-Bu)
    del Bu,wt
    visc_transport=2*nu*T.sum()
    Ddot=2*nu*dns.inner(g,a*g.q,stage.R*g.q)
    dd=stage.derivatives[1]
    direct_p=np.mean(euler)
    signed_p=sum(v.sum() for v in parts.values())
    rebuilt=parts['geometry'].sum()+parts['pressure'].sum()+parts['project_w'].sum()+parts['project_A'].sum()
    rebuilt+=2*parts['visc_w'].sum()+parts['visc_S'].sum()+visc_transport+2*np.mean(dot(v,v))
    # Transported scalar and both energy accounts.
    ft=-gp.real(1j*dot(g.k,gp.hat(u*f)))
    grad=gp.real(1j*g.k*state[3])
    flow=ft+dot(grad,u)
    coupling=avg(dm,P*flow)
    euler_zone=avg(mu,euler)+avg(dm,P*ft)
    quadP=euler_zone-sum(parts.values())-coupling
    e=dot(u,u)/2
    ecoef=np.einsum('ij...,i...->j...',A,u)
    def exchange(b):
        work=nu*dot(b,grad)
        return np.array([[np.mean((mu[j]*dm[i]-mu[i]*dm[j])*work)
                          for j in range(3)] for i in range(3)])
    diss_E=nu*np.einsum('ij...,ij...->...',A,A)
    diff_E=exchange(ecoef)
    diff_Z=exchange(zcoef)
    K=matrix(mu,u,u)/2
    rate_E=matrix(mu,u,ut)+matrix(dm*ft,u,u)/2
    energy=dict(K=K,rate=rate_E,pressure=matrix(mu,u,-gradp),projection=matrix(mu,u,residual),
                visc=matrix(mu,u,vu),mask=matrix(dm*flow,u,u)/2,
                loss=avg(mu,diss_E),diffusion=diff_E,
                ibp=avg(mu,dot(u,vu)+diss_E)-diff_E.sum(0))
    energy['quadrature']=rate_E-sum(energy[y] for y in ('pressure','projection','visc','mask'))
    peak=np.unravel_index(z.argmax(),gp.shape)
    marked=tuple((np.rint(x[0]/gp.period*np.array(gp.shape)).astype(int)%gp.shape))
    def sample(idx):
        o={name:val[(...,)+idx] for name,val in dict(u=u,w=w,A=A,H=H,
            acceleration=acc,jerk=jerk,gradp=gradp,residual=residual,r=r,diffusion=v,
            Dw=Dw,P=P,q=q,pressure=G,tilt=turning,mu=mu).items()}
        o['S']=sym(o['A']);o['Omega']=o['A']-o['S']
        o['x']=np.asarray(idx)/np.array(gp.shape)*gp.period
        return o
    closure=dict(trace=norm(trH+q),vorticity=d_err,pressure_axes=norm(hessian_axes.sum((0,1))-parts['pressure']),
                Pdot=abs(direct_p-dd-Ddot),material=abs(direct_p-signed_p),Zdd=abs(dd-rebuilt),
                E=abs(np.trace(rate_E.sum(0))+2*nu*z.mean()),
                pressure_work=abs(np.trace(energy['pressure'].sum(0))),
                kinetic_parts=norm(energy['quadrature'].sum(0)),reaction=panel.get('partition',0.))
    return dict(shape=gp.shape,closure=closure,P=avg(mu,P),G=matrix(mu,w,w)/2,terms=parts,
                Pdot=direct_p,Zdd=dd,Ddot=Ddot,cross_transport=T,plus_2nu_T=visc_transport,
                mask=coupling,quadrature=quadP,rate_P=euler_zone,energy=energy,
                loss_Z=avg(mu,diss_Z),diffusion_Z=diff_Z,diffusion_ibp=avg(mu,dot(w,v)+diss_Z)-diff_Z.sum(0),
                pressure_axes=hessian_axes.transpose(2,0,1),pressure=panel,reaction=reaction,
                rms_rho=np.sqrt(dot(residual,residual).mean()),grad_rms=np.sqrt(dot(r,r).mean()),
                mean=dict(A=avg(mu,A),S=sym(avg(mu,A).transpose(1,2,0)).transpose(2,0,1),Omega=avg(mu,A)-sym(avg(mu,A).transpose(1,2,0)).transpose(2,0,1),H=avg(mu,H),acc=avg(mu,acc),
                          jerk=avg(mu,jerk),w=avg(mu,w),u=avg(mu,u)),
                nearest_to_marker=sample(marked),omega_peak=sample(peak))


def inspect(folder,output,indices,extra=0,links=True):
    book=json.loads((folder/'run.json').read_text())
    spec=book['spec']
    g=Mesh([spec['N']]*3,spec['lens'])
    start=time.monotonic()
    output.mkdir(exist_ok=True,parents=True)
    for i in indices:
        r=book['rows'][i]
        path=folder/r['path']
        need(sha(path)==r['sha256'],'changed snapshot')
        dst=output/f'{i:03}.json.gz'
        if dst.exists():
            old=read(dst)
            need(old['solve']==r and old['observer']==sha(Path(__file__)) and
                 old['extra']==extra and old['links']==links,'changed diagnostics')
            continue
        with np.load(path) as data:
            o=frame(g,data['u'],data['x'],spec['nu'],extra,links)
        save(dst,dict(observer=sha(Path(__file__)),solve=r,extra=extra,links=links,**o))
        print(folder.name,i,round(time.monotonic()-start,1),round(o['Pdot'],5),
              round(max(o['closure'].values()),10),flush=True)


if __name__=='__main__':
    inspect(Path(sys.argv[1]),Path(sys.argv[2]),*[json.loads(s) for s in sys.argv[3:]])
