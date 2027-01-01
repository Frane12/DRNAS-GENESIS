"""Material probes and a signed three-time diagnostic, on the very same path."""
import numpy as np
from .core import Field
from .nhc import verify_frame


def drift(a, k, x, J):
    phase = np.exp(1j*np.einsum('i...,i->...', k, x))
    b = a*phase
    A = np.einsum('iabc,jabc->ij', 1j*b, k).real
    return b.sum((1, 2, 3)).real, A@J


def advance(v, w, k, x, J, h, lens=1.):
    # RK4 with piecewise linear interpolation between the actual output nodes.
    mid = (v+w)/2
    p, P = drift(v, k, x, J)
    q, Q = drift(mid, k, x+h*p/2, J+h*P/2)
    r, R = drift(mid, k, x+h*q/2, J+h*Q/2)
    s, S = drift(w, k, x+h*r, J+h*R)
    return (x+h*(p+2*q+2*r+s)/6)%(2*np.pi/lens), J+h*(P+2*Q+2*R+S)/6


def terminal(a, grid, h, nu, solver):
    """Bounded look-ahead from c. The predicted prefix must match all actual nodes."""
    k, q, mask = grid
    states = [a.copy()]
    for _ in range(9):
        states.append(solver.step(states[-1], k, q, mask, nu, h))
    b = 1j*solver.cross(k, states[-1])
    norm = np.linalg.norm(b.ravel())
    if not np.isfinite(norm) or norm < 1e-14:
        raise ValueError('zero/invalid terminal vorticity')

    def back(u, v):
        adv = sum(u[i]*solver.inv(1j*k[i]*v) for i in range(3))
        return mask*solver.fft(adv)-nu*q*v

    t = b/norm
    tests = [t]
    for j in range(9, 0, -1):
        v, w = solver.inv(states[j]), solver.inv(states[j-1])
        mid = (v+w)/2
        p = h*back(v,t)
        r = h*back(mid,t+p/2)
        s = h*back(mid,t+r/2)
        z = h*back(w,t+s)
        t = t+(p+2*r+2*s+z)/6
        tests.append(t)
    return list(zip(states, reversed(tests)))


def geometry(J, point):
    """Metric and circulation of the original label, retaining Galerkin leakage."""
    A, H, visc, rho = (np.array(point[k]) for k in ('A','H','viscous_A','projection_A'))
    velocity = A@J
    L = J.T@velocity
    pressure = -2*J.T@H@J
    diffusion = J.T@(visc+visc.T)@J
    truncation = J.T@(rho+rho.T)@J
    return dict(J=J.tolist(), C=(J.T@J).tolist(), Cdot=(L+L.T).tolist(), W=(L-L.T).tolist(),
                Cddot=(2*velocity.T@velocity+pressure+diffusion+truncation).tolist(),
                C_pressure=pressure.tolist(), C_viscous=diffusion.tolist(),
                C_projection=truncation.tolist(),
                Wdot_viscous=(J.T@(visc-visc.T)@J).tolist(),
                Wdot_projection=(J.T@(rho-rho.T)@J).tolist())


class Observer:
    def __init__(self, spec, grid, nu, solver):
        self.steps = spec['steps']
        self.dt = spec['T']/self.steps
        self.field = Field(spec['n'])
        self.grid, self.nu, self.solver = grid, nu, solver
        self.previous = self.x = None
        self.J = np.eye(3)
        self.window = []

    def add(self, i, a, row):
        k = self.grid[0]
        if self.previous is not None:
            self.x, self.J = advance(self.previous, a, k, self.x, self.J, self.dt)
        self.previous = a.copy()
        if i == self.steps-9:
            self.window = terminal(a, self.grid, self.dt, self.nu, self.solver)
        psi = None
        if self.window:
            predicted, psi = self.window.pop(0)
            if self.solver.err(predicted, a) > 1e-8:
                raise ValueError('adjoint field history mismatch')
        d = self.field.observe(a, k, self.nu, self.x, psi)
        if self.x is None:
            self.x = np.array(d['material']['x'])
        d['geometry'] = geometry(self.J, d['material'])
        d['material']['singular_values'] = np.linalg.svd(self.J, compute_uv=False).tolist()
        d['material']['volume_error'] = float(abs(np.linalg.det(self.J)-1))
        verify_frame(d, row)
        return d


def three_time(rows):
    if len(rows) < 10:
        return dict(status='INSUFFICIENT_NODES')
    seq = rows[-10:]
    data = [x['joint'] for x in seq]
    h = seq[-1]['t']-seq[-2]['t']
    # K(c)=K(b)=0. Trapezoidal quadrature includes the break at a=b-h.
    wt = h*h*np.r_[np.arange(9)/8, 0.]
    W = (2*data[-1]['Z'])**.5
    p = [d['adjoint'] for d in data]
    target = (p[-1]['pair']-9*p[-2]['pair']/8+p[0]['pair']/8)/W
    matrix = np.einsum('i,ijk->jk', wt, [d['principal']['adjoint'] for d in data])/W
    corr = wt @ np.array([x['projection'] for x in p])/W
    return dict(status='FIXED_WINDOW_ONLY', c=seq[0]['t'], a=seq[-2]['t'], b=seq[-1]['t'],
                matrix=matrix.tolist(), near=float(matrix[:, :3].sum()), far=float(matrix[:, 3].sum()),
                projection=float(corr), target=float(target), max_test_norm=max(x['norm'] for x in p),
                residual=float(target-matrix.sum()-corr), doubling_certified=False)
