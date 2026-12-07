"""Global diagnostics for dealiased real periodic velocity snapshots.

Floating point measurements on a 2pi cube. This module is not a PDE solver,
continuum enclosure, error estimator, or whole-space R3 adapter.
"""
import numpy as np


def periodic_snapshot(velocity, viscosity):
    u = np.asarray(velocity)
    if u.ndim!=4 or u.shape[0]!=3 or len(set(u.shape[1:]))!=1 or not 8<=u.shape[1]<=128:
        raise ValueError('real cubic velocity snapshot shape (3,N,N,N), 8<=N<=128 required')
    if not np.issubdtype(u.dtype,np.floating) or not np.isfinite(u).all():
        raise ValueError('finite real floating point velocity required')
    nu = float(viscosity)
    if not np.isfinite(nu) or nu<=0:
        raise ValueError('finite positive viscosity required')
    n = u.shape[1]
    freq = np.fft.fftfreq(n,1/n)
    k = np.array(np.broadcast_arrays(freq[:,None,None],freq[None,:,None],freq[None,None,:]))
    k2 = np.sum(k*k,axis=0)
    band = np.max(np.abs(k),axis=0)
    uh = np.fft.fftn(u,axes=(1,2,3),norm='forward')
    power = np.sum(np.abs(uh)**2,axis=0)
    total = float(np.sum(power))
    outside = float(np.sum(power[band>=n/3]))
    # Strict 3K<N ensures the cubic volume mean has no cyclic aliasing for
    # the retained trigonometric polynomial. Tolerance only admits roundoff.
    if outside>1e-22*max(total,np.finfo(float).tiny):
        raise ValueError('snapshot is not strictly 2/3 dealiased')
    divergence = np.sum(k*uh,axis=0)
    div2 = float(np.sum(np.abs(divergence)**2))
    grad2 = float(np.sum(k2*power))
    if div2>1e-20*max(grad2,np.finfo(float).tiny):
        raise ValueError('snapshot is not numerically divergence-free')
    # Remove roundoff outside support before evaluating the polynomial.
    uh[:,band>=n/3] = 0
    wh = 1j*np.array([k[1]*uh[2]-k[2]*uh[1], k[2]*uh[0]-k[0]*uh[2],
                      k[0]*uh[1]-k[1]*uh[0]])
    omega = np.fft.ifftn(wh,axes=(1,2,3),norm='forward').real
    wpower = np.sum(np.abs(wh)**2,axis=0)
    z = float(np.sum(wpower)/2)
    d = float(nu*np.sum(k2*wpower))
    production = 0.0
    for i in range(3):
        for j in range(3):
            derivative = np.fft.ifftn(1j*k[j]*uh[i],norm='forward').real
            production += float(np.mean(omega[i]*omega[j]*derivative))
    magnitude = np.sqrt(np.sum(omega**2,axis=0))
    row = {'E_mean':float(np.sum(np.abs(uh)**2)/2),'Z_mean':z,'P_mean':production,'D_mean':d,
           'peak_grid':float(np.max(magnitude)),
           'max_speed':float(np.max(np.sqrt(np.sum(u*u,axis=0)))),
           'divergence_l2_mean':float(np.sqrt(div2)),
           'discarded_energy_fraction':outside/total if total else 0.0,
           'high_enstrophy_fraction':float(np.sum(wpower[band>=.8*n/3])/(2*z)) if z else 0.0}
    if not all(np.isfinite(v) for v in row.values()):
        raise ValueError('nonfinite observable')
    return row
