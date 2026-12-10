"""Measure the instantaneous continuum pressure budget on periodic Galerkin snapshots."""
import argparse
import csv
import hashlib
from pathlib import Path
import numpy as np
from scipy import fft
from strain_tail import localized_initial


def prolong(field, n, size):
    modes = fft.fftfreq(n, 1/n).astype(int)
    support = np.flatnonzero(abs(modes) < n/3)
    target = modes[support] % size
    k = np.arange((n-1)//3+1)
    result = np.zeros((3, size, size, size//2+1), dtype=complex)
    result[np.ix_(np.arange(3), target, target, k)] = (size/n)**3*field[np.ix_(np.arange(3), support, support, k)]
    return result


def budget(U, nu):
    n = U.shape[1]
    size = 3*n//2
    assert size > 4*((n-1)//3)
    U = prolong(U, n, size)
    k = fft.fftfreq(size, 1/size)
    K = (k[:,None,None], k[None,:,None], fft.rfftfreq(size, 1/size)[None,None,:])
    q = sum(v*v for v in K)
    safe_q = np.where(q>0, q, 1.)
    def physical(field):
        return fft.irfftn(field, s=(size,)*3, axes=(-3,-2,-1), workers=2)
    def fourier(field):
        return fft.rfftn(field, axes=(-3,-2,-1), workers=2)
    def gradient(field):
        return np.stack([physical(1j*kj*field) for kj in K], axis=1)
    def curl(a):
        return np.stack([a[(j+2)%3,(j+1)%3] - a[(j+1)%3,(j+2)%3] for j in range(3)])
    # All scalar outputs here are per unit volume.
    A = gradient(U)
    omega = curl(A)
    stretch = np.einsum('ij...,j...->i...', A, omega)
    B = np.mean(np.sum(stretch**2, axis=0))
    W = np.mean(np.sum(omega*stretch, axis=0))
    Z = .5*np.mean(np.sum(omega**2, axis=0))
    phat = fourier(np.einsum('ij...,ji...->...',A,A))/safe_q
    del A
    phat[0,0,0] = 0.
    pressure = 0.
    for i,ki in enumerate(K):
        for j in range(i+1):
            pressure += (1 if i==j else 2)*np.mean(omega[i]*omega[j]*physical(-ki*K[j]*phat))
    lap = gradient(-q*U)
    lapomega = curl(lap)
    Q = -np.mean(np.sum(lapomega*omega,axis=0))
    viscous = nu*(2*np.mean(np.sum(lapomega*stretch,axis=0)) +
                  np.mean(np.einsum('i...,ij...,j...->...',omega,lap,omega)))
    del lap, lapomega, phat
    # Compute the full instantaneous PDE derivative independently using the Leray projection.
    u = physical(U)
    nl = fourier(np.stack([u[(i+1)%3]*omega[(i+2)%3]-u[(i+2)%3]*omega[(i+1)%3] for i in range(3)]))
    del u
    longitudinal = sum(kj*nl[j] for j,kj in enumerate(K))/safe_q
    for j,kj in enumerate(K):
        nl[j] -= kj*longitudinal + nu*q*U[j]
    deriv = gradient(nl)
    Wdot = (2*np.mean(np.sum(curl(deriv)*stretch,axis=0)) +
            np.mean(np.einsum('i...,ij...,j...->...',omega,deriv,omega)))
    error = abs(Wdot-(B-pressure+viscous))/max(1., B, abs(pressure), abs(viscous))
    assert error < 1.e-10
    return dict(Z=Z, Q=Q, W=W, B=B, P=pressure, viscous=viscous, Wdot=Wdot, identity_error=error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('driver', type=Path)
    parser.add_argument('source', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--grid', type=int, required=True)
    parser.add_argument('--phase', type=int, choices=(-1,1), required=True)
    parser.add_argument('--control', action='store_true')
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    driver = args.driver.read_text()
    assert hashlib.sha256(driver.encode()).hexdigest() == '14d7ca3156144492241f60749d0ecf71cfc2c2a04191330c49ae7c73ef7a8dbc'
    helpers = {}
    exec(driver.split('p=argparse.ArgumentParser(description=__doc__)')[0], helpers)
    n = args.grid
    g = helpers['load_field'](args.source,n,False,args.out.parent)
    nu = .02
    if args.control:
        x = 2*np.pi*np.arange(n)/n
        u = np.zeros((3,n,n,n))
        u[0] = np.sin(x)[None,:,None]
        u[1] = args.phase*np.sin(x)[:,None,None]
        u[2] = np.cos(x)[:,None,None]+np.cos(x)[None,:,None]
        U = g['ft'](u)
    else:
        U = localized_initial(n,g['U'])*np.where(abs(g['K'][0])<5, 1, args.phase)
    time = 0.
    rows = []
    for goal in ([0.] if args.control else [0.,.001,.003,.006]):
        while time < goal-1.e-14:
            nl, vmax = g['nonlinear'](U)
            dt = min(.00025,.20*(2*np.pi/n)/vmax,goal-time)
            x = -dt*nu*g['q']
            em = np.expm1(x)
            h1 = np.ones_like(x)
            np.divide(em,x,out=h1,where=x!=0)
            h2 = .5+x/6+x*x/24
            np.divide(em-x,x*x,out=h2,where=abs(x)>1.e-4)
            prediction = np.exp(x)*U+dt*h1*nl
            nl2,_ = g['nonlinear'](prediction)
            U = g['project'](prediction+dt*h2*(nl2-nl))
            time += dt
        r = budget(U,nu)
        if args.control:
            assert abs(r['P']+.5*args.phase) < 1.e-11 and abs(r['B']-.5)<1.e-11
            assert abs(r['Wdot']-(1+args.phase)/2) < 1.e-11
        if not rows:
            z0 = r['Z']
            tau = z0/(nu*r['Q'])
        wplus=max(0.,r['W'])
        F=1+(r['Z']/z0)**2+(tau*wplus/z0)**2
        C=2*(r['Z']*r['W']+tau**2*wplus*r['Wdot'])/(z0*z0*r['Z']*F)
        rows.append(dict(t=goal, **r, pressure_fraction=r['P']/r['B'], F=F, C_required=C))
    with args.out.open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    main()
