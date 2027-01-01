"""CORE. Reconstruct physical fields from one normalised Fourier velocity.
All real-space products use a grid larger than 5K in each direction.
The finite projection correction is never silently charged to the pressure.
"""
import numpy as np
from scipy import fft
from scipy.special import spherical_jn
from . import RADIUS


def real(a):
    return fft.irfftn(a, axes=(-3, -2, -1), norm="forward")


def hat(a):
    return fft.rfftn(a, axes=(-3, -2, -1), norm="forward")


def mv(A, w):
    return np.einsum("ij...,j...->i...", A, w)


def dot(a, b):
    return np.einsum("i...,i...->...", a, b)


def sym(A):
    return (A + A.swapaxes(0, 1)) * .5


def curl(A):
    return np.stack((A[2, 1]-A[1, 2], A[0, 2]-A[2, 0], A[1, 0]-A[0, 1]))


def axes(S, w, drives, psi):
    """Signed spectral measures. Equal weights within a cluster are bookkeeping."""
    lam, V = np.linalg.eigh(np.moveaxis(S, (0, 1), (-2, -1)))
    gaps = np.diff(lam, axis=-1)
    lo, hi = np.moveaxis(gaps <= 1e-7*np.maximum(1., abs(lam).max(-1, keepdims=True)), -1, 0)
    groups = [(lo & ~hi, slice(0, 2)), (hi & ~lo, slice(1, 3)), (lo & hi, slice(3))]

    def project(x):
        return np.einsum("...ji,j...->...i", V, x)

    def pool(x):
        for select, columns in groups:
            if select.any():
                x[select, columns] = x[select, columns].mean(-1, keepdims=True)
        return x.mean(axis=(0, 1, 2)).tolist()

    wi = project(w)
    fi = lam*wi
    r = np.sqrt(np.sum(lam**2,axis=-1) + dot(w,w)/2)
    top = lam[...,2]
    shift = r/np.sqrt(6)
    shape = 2*(top-shift)**2*(top+2*shift)
    alignment = .5*(top*dot(w,w)-np.sum(wi*fi,axis=-1))
    values = dict(Z=pool(.5*wi**2), P=pool(wi*fi), Q=pool(fi**2),
                  pooled_fraction=float(np.mean(lo | hi)),
                  shape_deficit=float(shape.mean()), alignment_deficit=float(alignment.mean()),
                  ideal=float(2*np.mean(r**3)/(3*np.sqrt(6))),
                  Q_positive=float(np.mean(np.sum((lam.clip(min=0)*wi)**2, axis=-1))),
                  middle_Y=float(np.mean(lam[..., 1].clip(min=0)**2*np.sum(lam**2, axis=-1))))
    for key, test in [('work', fi), ('adjoint', None if psi is None else project(psi))]:
        if test is not None:
            values[key] = np.array([pool(test*project(d)) for d in drives]).T.tolist()
    return values, -4*lam.prod(-1)


def point(x, a, k, nu, ph, kp, rho):
    """Trigonometric evaluation, including all pressure modes and mixed terms."""
    phase = np.exp(1j*np.einsum('i...,i->...', k, x))
    b = a*phase
    A = np.einsum('iabc,jabc->ij', 1j*b, k).real
    w, S = curl(A), sym(A)
    lap = -b*dot(k, k)
    lap_A = np.einsum('iabc,jabc->ij', 1j*lap, k).real
    lw = curl(lap_A)
    mixed = np.zeros(3)
    for km in k:
        dA = -np.einsum('iabc,jabc->ij', b*km, k).real
        mixed -= 2*nu*sym(dA)@curl(dA)
    # ph is a real-FFT half spectrum, Nyquist and zero planes count once.
    e = np.exp(1j*np.einsum('i...,i->...', kp, x))
    e[..., 1:-1] *= 2
    p = ph*e
    projection = rho*e
    grad_rho = np.einsum('iabc,jabc->ij', 1j*projection, kp).real
    grad = np.einsum('iabc,abc->i', kp, 1j*p).real
    H = -np.einsum('iabc,jabc->ij', kp*p, kp).real
    u, vu = b.sum((1, 2, 3)).real, nu*lap.sum((1, 2, 3)).real
    F = S@w
    omega2 = w@w
    alpha = float(w@F/omega2) if omega2 > 1e-22 else None
    turning = None if alpha is None else float(np.linalg.norm(F-alpha*w))
    return dict(x=x.tolist(), u=u.tolist(), A=A.tolist(), omega=w.tolist(),
                strain=np.linalg.eigvalsh(S).tolist(), pressure=float(p.real.sum()),
                grad_p=grad.tolist(), H=H.tolist(), alpha=alpha, turning=turning,
                viscous_A=(nu*lap_A).tolist(), projection_A=grad_rho.tolist(),
                projection_u=projection.sum((1,2,3)).real.tolist(),
                viscous_u=vu.tolist(), viscous_omega=(nu*lw).tolist(),
                F=F.tolist(), pressure_drive=(-H@w).tolist(), mixed=mixed.tolist(),
                acceleration_RHS=(vu-grad).tolist(), vorticity_RHS=(F+nu*lw).tolist(),
                response_RHS=(-H@w+mixed).tolist())


def acceleration_channels(ah, k, q, nu, S, w, F, pressure, iso, rho):
    """Independent material split of Z''. Averages are per unit volume."""
    def avg(v):
        return float(np.mean(v))
    dA = real(1j*rho[:,None]*k)
    correction = 2*avg(dot(curl(dA),F))+avg(dot(w,mv(sym(dA),w)))
    lap = real(-1j*ah[:,None]*k*q)
    lw = curl(lap)
    grad_w = np.array([curl(real(-ah[:,None]*k*ki)) for ki in k])
    # Full matrix, including both off-diagonal entries in the contraction.
    transport = np.mean(S*np.einsum('ic...,jc...->ij...',grad_w,grad_w),axis=(2,3,4))
    stretch = 4*avg(dot(lw,F))
    strain = avg(dot(w,mv(sym(lap),w)))
    linear = stretch+strain+2*float(transport.sum())
    quadratic = 2*avg(dot(lw,lw))
    geometry = avg(dot(F,F))
    isotropic = avg(dot(w,iso))
    deviatoric = avg(dot(w,pressure-iso))
    total = geometry+isotropic+deviatoric+correction+nu*linear+nu**2*quadratic
    return dict(geometry=geometry, pressure_iso=isotropic, pressure_dev=deviatoric,
                projection=correction, nu=nu, nu_D=-nu*avg(dot(w,lw)),
                lap_omega=stretch, lap_strain=strain, transport=transport.tolist(),
                linear=linear, quadratic=quadratic, Zddot=total)


class Field:
    def __init__(self, n, lens=(1.,1.,1.)):
        self.lens = np.asarray(lens)
        shape = np.broadcast_to(n,(3,))
        K = (shape-1)//3
        def padded(k):
            m = fft.next_fast_len(5*int(k)+1, real=True)
            return m if m%2==0 else 2*fft.next_fast_len((m+1)//2, real=True)
        self.shape = [padded(k) for k in K]
        self.n = self.shape[0] if np.isscalar(n) else self.shape
        i,j = [np.r_[0:l+1, -l:0] for l in K[:2]]
        self.sel = (slice(None), i[:,None], j, slice(K[2]+1))
        v = [np.rint(fft.fftfreq(m)*m) for m in self.shape[:2]]
        modes = np.stack(np.meshgrid(*v,np.arange(self.shape[2]//2+1),indexing='ij'))
        self.k = modes*self.lens[:,None,None,None]
        self.q = dot(self.k,self.k)
        self.shell = np.all(abs(modes)<=K[:,None,None,None],axis=0)
        z = np.sqrt(self.q)*RADIUS
        self.ball = 3*spherical_jn(1, z)/np.where(z > 0, z, 1)
        self.ball[0, 0, 0] = 1

    def pad(self, a):
        v = np.zeros_like(self.k, dtype=complex)
        v[self.sel] = a[self.sel]
        return v

    def observe(self, a, k0, nu, particle, psi=None):
        k, q = self.k, self.q
        ah = self.pad(a)
        u = real(ah)
        A = real(1j*ah[:, None]*k)
        S, w = sym(A), curl(A)
        F = mv(S, w)
        W = dot(w, w)
        P = dot(w, F)
        # Poisson reconstruction and a separate momentum reconstruction.
        src = np.einsum('ij...,ji...->...', A, A)
        ph = hat(src)/np.maximum(q, 1)
        ph[0, 0, 0] = 0
        adv = -hat(mv(A, u))
        H = real(-k[:, None]*k*ph)
        trace_error = float(np.max(abs(np.trace(H, axis1=0, axis2=1)+src)))
        pressure = -mv(H, w)
        del H, A
        # The far Hessian is the ball average of the traceless Hessian.
        far = -mv(real(-k[:, None]*k*(ph*self.ball)), w) - w*real(q*ph*self.ball)/3
        iso = w*(src/3)
        mixed = np.zeros_like(w)
        for km in k:
            dA = real(-ah[:, None]*k*km)
            mixed -= 2*nu*mv(sym(dA), curl(dA))
        del dA
        drives = (iso, pressure-iso-far, mixed, far)
        G = pressure+mixed
        test = None if psi is None else real(self.pad(psi))
        principal, C = axes(S, w, drives, test)
        # Correction induced by projecting the full acceleration on the solver cube.
        full = adv-1j*k*ph-nu*q*ah
        def product_tangent(v):
            d = real(1j*v[:, None]*k)
            return mv(sym(d), w)+mv(S, curl(d))
        rho = -full*~self.shell
        acceleration = acceleration_channels(ah,k,q,nu,S,w,F,pressure,iso,rho)
        correction = product_tangent(rho)
        Ft = product_tangent(full*self.shell)
        Fh = hat(F)
        cost = float(nu*np.mean(dot(F, real(q*Fh))))
        omega_peak = W.max()
        index = np.unravel_index(np.argmax(W >= omega_peak-1e-11*max(1., omega_peak)), W.shape)
        peak = np.array(index)*(2*np.pi/(self.lens*self.shape))
        if particle is None:
            particle = peak.copy()
        pmean = real(self.ball*hat(P))
        cmean = real(self.ball*hat(C))
        overlap = np.minimum(pmean, cmean)
        work = np.array([np.mean(dot(F, v)) for v in drives])
        norm2 = float(np.mean(dot(G, G)))
        cart = {key: value.mean((1, 2, 3)).tolist() for key, value in
                [('E', .5*u*u), ('Z', .5*w*w), ('P', w*F), ('Q', F*F), ('work', F*G)]}
        out = dict(grid=self.n, acceleration=acceleration, cartesian=cart, principal=principal,
                   E=float(np.mean(dot(u,u))/2), Z=float(W.mean()/2), P=float(P.mean()),
                   Q=float(np.mean(dot(F,F))), C=float(C.mean()),
                   helicity=float(np.mean(dot(u,w))), Qdot_half=float(np.mean(dot(F, Ft))),
                   loss=cost, work=work.tolist(), total_work=float(np.mean(dot(F, G))),
                   projection_work=float(np.mean(dot(F, correction))),
                   projection_rms=float(np.mean(dot(correction, correction))**.5),
                   response_norm2=norm2, gram=[[float(np.mean(dot(r, s))) for s in drives] for r in drives],
                   trace_error=trace_error, poisson_error=float(np.max(abs(q*ph+1j*dot(k,adv)))),
                   overlap=float(overlap.mean()), overlap_positive=float(np.maximum(overlap,0).mean()),
                   mismatch=float(np.mean(abs(pmean-cmean))),
                   peak=point(peak, a, k0, nu, ph, k, rho),
                   material=point(particle, a, k0, nu, ph, k, rho))
        if test is not None:
            out['adjoint'] = dict(pair=float(np.mean(dot(w, test))),
                                  norm=float(np.mean(dot(test,test))**.5),
                                  work=[float(np.mean(dot(test, v))) for v in drives],
                                  projection=float(np.mean(dot(test, correction))))
        return out
