"""NHC research checker. No admission to the theorem/certificate registry."""
import math
import numpy as np


def require(ok, message):
    if not ok:
        raise ValueError("NHC 3D: " + message)


def equal(x, y, name, tol=1e-8):
    a, b = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    require(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
            and np.allclose(a, b, atol=tol, rtol=tol), name)


def replay(reference, stored, path='joint'):
    """Recompare every leaf after independent velocity/RK4 reconstruction."""
    if isinstance(reference, dict):
        require(isinstance(stored, dict) and reference.keys() == stored.keys(), path)
        for k, v in reference.items():
            replay(v, stored[k], path+'.'+k)
    elif isinstance(reference, list):
        require(isinstance(stored, list) and len(reference) == len(stored), path)
        for j, v in enumerate(reference):
            replay(v, stored[j], path+str(j))
    elif isinstance(reference, (float, np.floating)):
        require(type(stored) in (float, int) and math.isfinite(stored) and
                math.isclose(reference, stored, rel_tol=1e-7, abs_tol=1e-8), path)
    else:
        require(type(reference) is type(stored) and reference == stored, path)


def verify_frame(d, original):
    for field in ('E', 'Z', 'P'):
        equal(d[field], original[field], 'same flow '+field)
    pr = d['principal']
    require(0 <= pr['pooled_fraction'] <= 1, 'pooled fraction')
    for axis in (pr, d['cartesian']):
        for key in ('Z', 'P', 'Q'):
            require(len(axis[key]) == 3, 'three directions')
            equal(sum(axis[key]), d[key], key)
        equal(np.sum(axis['work']), d['total_work'], 'signed work')
    equal(sum(d['cartesian']['E']), d['E'], 'kinetic energy')
    require(np.shape(pr['work']) == (3, 4), 'three directions by four signed sources')
    equal(np.sum(pr['work'], axis=0), d['work'], 'source columns')
    equal(pr['ideal']-pr['shape_deficit']-pr['alignment_deficit'],d['P'],'cubic deficit')
    c = d['acceleration']
    equal(c['linear'],c['lap_omega']+c['lap_strain']+2*np.sum(c['transport']),'gradient transport')
    require(np.shape(c['transport'])==(3,3),'gradient transport shape')
    equal(c['transport'],np.array(c['transport']).T,'gradient transport symmetry')
    equal(c['geometry'],d['Q'],'stretching norm')
    equal(c['Zddot'],sum(c[k] for k in ('geometry','pressure_iso','pressure_dev','projection'))
          + c['nu']*c['linear'] + c['nu']**2*c['quadratic'],'complete acceleration')
    equal(c['nu_D'],original['D'],'viscous cost counted once')
    equal(c['Zddot'],2*original['Z']**3*(original['Htau']+4*original['H']**2),
          'pressure and projected Leray acceleration')
    equal(d['C'], d['P'], 'Betchov')
    equal(d['overlap']+.5*d['mismatch'], d['P'], 'co-located averages')
    equal(d['Qdot_half']+d['loss'], d['total_work']+d['projection_work'], 'Galerkin Q')
    require(d['loss'] >= -1e-10 and d['Q'] >= 0 and d['Z'] >= 0, 'dissipation')
    require(d['P']**2 <= 2*d['Z']*d['Q'] + 1e-8*max(1., d['P']**2), 'moment cone')
    equal(d['trace_error'], 0, 'pressure trace')
    equal(d['poisson_error'], 0, 'pressure via advection')
    gram = np.asarray(d['gram'])
    require(gram.shape == (4, 4), 'source Gram shape')
    equal(gram, gram.T, 'symmetry')
    require(np.linalg.eigvalsh(gram)[0] >= -1e-8*max(1., np.trace(gram)), 'Gram PSD')
    equal(gram.sum(), d['response_norm2'], 'interference')
    if 'adjoint' in d:
        equal(np.sum(pr['adjoint'], axis=0), d['adjoint']['work'], 'adjoint projections')
    for key in ('peak', 'material'):
        p = d[key]
        A, w, H = map(np.asarray, (p['A'], p['omega'], p['H']))
        equal(np.trace(A), 0, 'local divergence')
        equal(w, [A[2,1]-A[1,2], A[0,2]-A[2,0], A[1,0]-A[0,1]], 'curl')
        equal(H, H.T, 'pressure symmetry')
        equal(np.trace(H), -np.trace(A@A), 'local Hessian')
        equal(A@w, p['F'], 'stretching')
        equal(np.linalg.eigvalsh((A+A.T)/2), p['strain'], 'local strain')
        equal(-H@w, p['pressure_drive'], 'pressure vector')
        equal(-H@w+p['mixed'], p['response_RHS'], 'response vector')
        equal(A@w+p['viscous_omega'], p['vorticity_RHS'], 'vorticity vector')
        equal(np.subtract(p['viscous_u'], p['grad_p']), p['acceleration_RHS'], 'momentum')

    g, m = d['geometry'], d['material']
    J, C, W = map(np.asarray, (g['J'], g['C'], g['W']))
    A, H, visc, rho = (np.array(m[k]) for k in ('A','H','viscous_A','projection_A'))
    K = -H+visc+rho
    equal(C, J.T@J, 'material metric')
    equal(W, J.T@(A-A.T)@J, 'material circulation')
    equal(g['Cdot'], J.T@(A+A.T)@J, 'metric derivative')
    equal(g['Cddot'], J.T@(2*A.T@A+K+K.T)@J, 'metric curvature')
    equal(np.add(g['Wdot_viscous'],g['Wdot_projection']), J.T@(K-K.T)@J, 'rotation budget')
    equal(g['C_pressure'], -2*J.T@H@J, 'pressure curvature')
    equal(np.linalg.det(C), np.linalg.det(J)**2, 'volume relation')
