"""One padded reconstruction per audited node. Local ledgers are views of the same fields."""
import numpy as np
from scipy import fft
from .flow import Mesh,Stage,SIGNS,mv,sym,norm,cross,need,AXES


def triads(s):
    """Signed work [channel,axis,receiver,transported or stretched,advector or strain]."""
    g = s.g
    u,w = g.real(np.stack([s.a,s.w])[:,None]*g.bins[:,None])
    A,B = g.gradient(np.stack([s.a,s.w])[:,None]*g.bins[:,None])
    def pair(x,y):
        a,b = [np.moveaxis(t.reshape(7,3,-1),0,1) for t in (x,y)]
        return (a@b.swapaxes(1,2))/g.size
    channels = [[],[],[]]
    for h in range(7):
        channels[0].append(-pair(u,np.einsum('bij...,j...->bi...',A,u[h])))
        channels[1].append(-pair(w,np.einsum('bij...,j...->bi...',B,u[h])))
        channels[2].append(pair(w,np.einsum('ij...,bj...->bi...',A[h],w)))
    return np.moveaxis(np.array(channels),1,-1)


def partitions(s,dye,derivative):
    # Eulerian cosine windows and labels transported by the same RK stages.
    g = s.g
    fixed = np.prod((1+SIGNS[:,:,None]*np.cos(g.phase).reshape(3,-1))/2,axis=1)
    passive = g.real(dye).reshape(3,-1)
    material = (1+.2*SIGNS@passive)/8
    drift = .2*SIGNS@g.real(derivative).reshape(3,-1)/8
    leak = drift+.2*SIGNS@mv(g.gradient(dye),s.u).reshape(3,-1)/8
    W = np.vstack([fixed,material])
    Wt = np.vstack([np.zeros_like(fixed),drift])
    return W,Wt,dict(volume=W.mean(1),volume_rate=Wt.mean(1),minimum=float(material.min()),
                     dye_residual_rms=np.sqrt(np.mean(leak**2,axis=1)),
                     partition=max(norm(fixed.sum(0)-1),norm(material.sum(0)-1),norm(drift.sum(0))))


def pair_ledger(g,b,db,sources,W,Wt):
    """[zone,component,storage/direct derivative/motion/four signed works,band,band].
    Eulerian transport and diffusion are left in differential form. They include
    boundary flux, so a separate boundary-work charge would double count it.
    """
    primitive = g.real(b*g.bins[:,None]).reshape(7,3,-1).swapaxes(0,1)
    def contract(v,weights,half=False):
        result = []
        for mask in weights:
            p = (primitive*mask)@v.swapaxes(1,2)/g.size
            result.append((p+p.swapaxes(1,2))*(.25 if half else .5))
        return np.array(result)
    def rate(v):
        return contract(g.real(g.bins[:,None]*v).reshape(7,3,-1).swapaxes(0,1),W)
    moving = contract(primitive,Wt,True)
    fields = [contract(primitive,W,True),rate(db)+moving,moving]
    fields.extend(rate(v) for v in sources)
    return np.stack(fields,axis=2)


def mean(x):
    return x.mean(axis=AXES)


def lifted(stage):
    small = stage.g
    # Weighted quartics involve four factors and a transported, K-limited label.
    shape = [fft.next_fast_len(5*int(k)+1,real=True) for k in small.K]
    g = Mesh(shape,small.lens,2*small.K)
    keep = (abs(g.modes)<=small.K[:,None]).all(0)
    need(np.array_equal(g.modes[:,keep],small.modes),'padded mode ordering')
    def pad(v):
        b = np.zeros((*v.shape[:-1],len(keep)),complex)
        b[...,keep] = v
        return b
    return Stage(g,pad(stage.a),stage.nu),keep,pad


def tensor(M,W):
    return (W@M.reshape(9,-1).T/W.shape[1]).reshape(len(W),3,3)


def production(s,R,rho,W,Wt):
    g,u,w,S,F,nu = s.g,s.u,s.omega,sym(s.A),s.stretch,s.nu
    H = s.hessian
    err = g.gradient(rho)
    leak = g.real(g.curl(rho))
    At = g.gradient(R)
    wt = g.real(g.curl(R))
    def outer(l,T,r):
        return l[:,None]*T*r
    def vary(dw,dS):
        return outer(dw,S,w)+outer(w,dS,w)+outer(w,S,dw)
    M = outer(w,S,w)
    drift = np.zeros_like(M)
    mixed = np.zeros_like(M)
    transport = np.zeros((3,3))
    for j in range(3):
        dw = s.B[:,j]
        dS = sym(g.gradient(1j*g.k[j]*s.a))
        drift -= u[j]*vary(dw,dS)
        mixed -= 2*nu*(outer(dw,dS,w)+outer(w,dS,dw)+outer(dw,S,dw))
        transport[j] = mean(S[j]*np.einsum('i...,ik...->k...',dw,s.B))
    heat = g.real(-nu*g.q*g.hat(M))
    iso = np.eye(3)[:,:,None,None,None]*np.trace(H,axis1=0,axis2=1)/3
    deform = -sym(np.einsum('ik...,kj...->ij...',s.A,s.A))
    terms = dict(motion=tensor(M,Wt),advection=tensor(drift,W),heat=tensor(heat,W),
                 stretch=tensor(outer(F,S,w)+outer(w,S,F),W),deformation=tensor(outer(w,deform,w),W),
                 pressure_iso=tensor(outer(w,-iso,w),W),pressure_dev=tensor(outer(w,iso-H,w),W),
                 viscous_cross=tensor(mixed,W),projection=tensor(vary(leak,sym(err)),W))
    MP = dict(storage=tensor(M,W),derivative=tensor(vary(wt,sym(At)),W)+terms['motion'],**terms)
    # A separate acceleration identity, including transport of the vorticity gradient.
    lap = g.real(-g.q*s.w)
    split = dict(geometry=float(mean((F*F).sum(0))),
                 pressure=float(-mean((w*mv(H,w)).sum(0))),
                 projection=float(terms['projection'][:8].sum()),
                 lap_omega=float(4*nu*mean((lap*F).sum(0))),
                 lap_strain=float(nu*mean((w*mv(sym(g.gradient(-g.q*s.a)),w)).sum(0))),
                 gradient_transport=2*nu*float(transport.sum()),
                 quadratic=float(2*nu**2*mean((lap*lap).sum(0))))
    return MP,split,transport,At


def jerk(s,R,Rt,At,rho,keep):
    """Both Eulerian u_tt and material D_t^2 u. The pressure derivative is full."""
    g,nu = s.g,s.nu
    r = g.real(R)
    p_t = 2*g.invq*g.hat(np.einsum('ij...,ji...->...',At,s.A))
    advection_t = mv(At,s.u)+mv(s.A,r)
    dp = 1j*g.k*p_t
    residual_t = (g.hat(advection_t)+dp)*~keep
    acc = R-s.adv
    j = g.real(Rt)+advection_t+mv(g.gradient(acc),s.u)
    from_pressure = (-g.real(dp)-mv(s.hessian,s.u)+g.real(-nu*g.q*R+residual_t)
                     +mv(g.gradient(-nu*g.q*s.a+rho),s.u))
    # Differentiate the solenoidal convective operator twice for the scalar jerk.
    rtt = -g.project(g.hat(mv(g.gradient(Rt),s.u)+2*mv(At,r)+mv(s.A,g.real(Rt))))*keep-nu*g.q*Rt
    z3 = np.sum(g.weight*g.q*(3*R.conj()*Rt+s.a.conj()*rtt).real)
    return j,acc,float(z3),norm(j-from_pressure),norm(Rt+(g.hat(advection_t)+dp)*keep+nu*g.q*R)


def detail(stage,markers):
    """Rich views only at selected times. No auxiliary flow enters the spatial sums."""
    s,keep,pad = lifted(stage)
    g = s.g
    dye,x,J = markers
    derivative,_,_ = stage.markers(*markers)
    W,Wt,labels = partitions(s,pad(dye),pad(derivative))
    R,Rt = pad(stage.R),pad(stage.tangent)
    rho = -s.N*~keep
    MP,split,transport,At = production(s,R,rho,W,Wt)
    j,acc,z3,jerr,terr = jerk(s,R,Rt,At,rho,keep)
    full = s.channels.copy()
    # Discarded modes in the last bin (or any intersecting radial bin) belong to
    # the projection remainder even though the retained solver residual is tiny.
    full[3] = rho
    full[7] = g.curl(rho)
    E = pair_ledger(g,s.a,R,full[:4],W,Wt)
    Z = pair_ledger(g,s.w,g.curl(R),full[4:],W,Wt)
    def local(field):
        return np.einsum('zn,in->zi',W,field.reshape(3,-1))/g.size
    vectors = dict(u=local(s.u),omega=local(s.omega),stretch=local(s.stretch),
                   u_t=local(g.real(R)),u_tt=local(g.real(Rt)),material_a=local(g.real(acc)),
                   material_jerk=local(j),pressure_force=local(g.real(full[1])),
                   viscous=local(g.real(full[2])),projection=local(g.real(rho)))
    pressure_error = norm(g.q*s.pressure+1j*(g.k*s.adv).sum(0))
    def breakdown(value):
        return tensor(value,W)
    # Sample actual tagged points and the separate, moving vorticity maximum.
    peak = np.array(np.unravel_index((stage.omega**2).sum(0).argmax(),stage.g.shape))
    points = np.column_stack([x,peak*g.period/stage.g.shape])
    def at(a):
        return g.point(a,points)
    point = dict(x=points,u=at(s.a),omega=at(s.w),acceleration=at(acc),
                 grad_p=at(1j*g.k*s.pressure),projection=at(rho),
                 A=at(1j*s.a[:,None]*g.k),H=at(-g.k[:,None]*g.k*s.pressure),J=J)
    return dict(E=E,Z=Z,M=MP,zone_vectors=vectors,A=breakdown(s.A),S=breakdown(sym(s.A)),
                H=breakdown(s.hessian),labels=labels,points=point,triads=triads(stage),
                acceleration=split,T=transport,Z3=z3,
                projection_rms=float(np.sqrt((g.weight*abs(rho)**2).sum())),
                jerk_rms=float(np.sqrt(mean((j*j).sum(0)))),
                checks=dict(pressure=pressure_error,trace=norm(np.trace(s.hessian,axis1=0,axis2=1)
                       +np.einsum('ij...,ji...->...',s.A,s.A)),jerk=jerr,tangent=terr,
                       momentum=norm(R-full[:4].sum(0)),curl=norm(g.curl(R)-full[4:].sum(0))))
