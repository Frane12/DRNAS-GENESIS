"""Periodic Galerkin controls for the Discovery 2 panel. Physical, not index, gradients."""
import numpy as np
from scipy import fft
from common import require
import physics_first as physics

OBLIQUE = np.sqrt([3., 2., 6.])


def grid(shape, lens):
    modes = np.asarray(np.meshgrid(*[np.rint(fft.fftfreq(n)*n) for n in shape], indexing='ij'))
    k = modes * lens[:,None,None,None]
    cutoff = (np.array(shape)-1)//3
    mask = (abs(modes) <= cutoff[:,None,None,None]).all(0)
    edge = mask & (abs(modes) >= .8*cutoff[:,None,None,None]).any(0)
    return (k, (k*k).sum(0), mask), edge


def initial(spec, shape, mesh):
    k, q, mask = mesh
    family = spec['family']
    x,y,z = np.meshgrid(*[2*np.pi*np.arange(n)/n for n in shape], indexing='ij')
    if family == 'oblique':
        e = spec['epsilon']
        v = [np.sin(y)+e*np.cos(z), e*(np.sin(x)+np.sin(z)), np.sin(x)]
    elif family == 'multiband':
        v = [np.sin(y)+.18*np.cos(3*z), np.cos(z)+.21*np.sin(2*x),
             np.sin(x)+.16*np.cos(3*y)+.12*np.cos(x)*np.sin(y)]
    else:
        return physics.initial(dict(case=family,n=shape[0],seed=spec.get('seed',17)),*mesh)
    return physics.project(physics.fft(np.array(v)),k,q,mask)


def energy(a):
    return float(np.sum(abs(a)**2)/2)


def state(spec, shape):
    lens = OBLIQUE if spec['family']=='oblique' else np.ones(3)
    mesh, edge = grid(shape, lens)
    a = initial(spec, shape, mesh)
    if 'energy' in spec:
        a *= np.sqrt(spec['energy']/energy(a))
    require(np.max(abs((mesh[0]*a).sum(0))) < 1e-12, 'initial divergence')
    return mesh, edge, lens, a


def scales(a, mesh, edge):
    mass = mesh[1]*np.sum(abs(a)**2,axis=0)
    return float(mass.sum()/2), float(mass[edge].sum()/mass.sum())
