"""Cross terms of the signed sources on the energy clock, after time integration.

The first five columns use only the physical rates at samples. Column six is
the Galerkin residual. Column seven uses measured endpoints and is kept apart.
"""
import numpy as np


def gram(rows, delta, ratio=16):
    if not (0 < delta < 1 and ratio > 1):
        raise ValueError('invalid energy ratios')
    t, E, Q = np.asarray([[r[k] for r in rows] for k in ('t', 'E', 'Q')])
    if not (np.all(np.diff(E)<0) and np.all(np.diff(t)>0)):
        raise ValueError('clock')
    u = E[::-1]-E[-1]
    R = np.asarray([r['R'] for r in rows])
    work = (R[1:]+R[:-1])*np.diff(t)[:,None]/2
    increments = np.column_stack((work, np.diff(Q)-work.sum(axis=1)))
    primitive = np.vstack((np.zeros(7),increments.cumsum(axis=0)))[::-1]
    lo = u[-1]/ratio
    x = np.unique(np.r_[u,delta*u,lo])
    x = x[x>=lo]
    d = np.column_stack([np.interp(x,u,p)-np.interp(x/delta,u,p)
                         for p in primitive.T])/(1-delta)
    # G = integral u D_i D_j du/(1-delta)^2. The integrand is cubic on each cell.
    h = np.diff(x)
    a, b = d[:-1], d[1:]
    G = ((a.T*(h*(3*x[:-1]+x[1:])/12))@a +
         (b.T*(h*(x[:-1]+3*x[1:])/12))@b)
    cross = (a.T*(h*(x[:-1]+x[1:])/12))@b
    G += cross + cross.T
    # Compare with Gaussian quadrature, including the complete signed sum.
    check = np.zeros_like(G)
    norm = 0.
    for z in (.5-.5/np.sqrt(3), .5+.5/np.sqrt(3)):
        v = (1-z)*a+z*b
        w = h*(x[:-1]+z*h)/2
        check += (v.T*w)@v
        norm += w@(v.sum(axis=1)**2)
    if not np.allclose(G,check,rtol=1.e-10,atol=1.e-20) or not np.isclose(
            G.sum(),norm,rtol=1.e-8,atol=1.e-19+1.e-13*np.trace(G)):
        raise ValueError('cross-term mismatch')
    p = G[:5,:5]
    pressure = p[2,2]
    interaction = 2*(p[2].sum()-pressure)
    remaining = p.sum()-pressure-interaction
    initial = u[-1]*Q[0]
    # Compare the upper bound with an independent integral on the same prefix.
    J = h@((np.interp(x,u,Q[::-1])[1:]+np.interp(x,u,Q[::-1])[:-1])/2)
    if delta < 1/ratio:
        raise ValueError('window exceeds prefix')
    upper = initial + np.sqrt(np.log(ratio)*norm)
    if J>upper+1e-12:
        raise ValueError('log-clock inequality')
    return dict(delta=delta,ratio=ratio,gram=G.tolist(),J_prefix=J,start=initial,
                upper=upper,physical_gram=p.sum(),pressure=pressure,
                other=remaining,interaction=interaction,with_cut=G[:6,:6].sum(),
                with_time_error=norm)


def partition(rows):
    a,b=[next(r for r in rows if abs(r['t']-q)<1.e-9) for q in (.4,.475)]
    if min(a['eta'],b['eta'])<=0:
        raise ValueError('positive-eta endpoint split unavailable')
    ca,cb=[r['C']*r['chi'] for r in (a,b)]
    factor=(ca+cb)*(a['eta']+b['eta'])/2
    weights={k:factor*(b['zones'][k]['eta']-a['zones'][k]['eta']) for k in a['zones']}
    residual=factor*(b['sample_residual']-a['sample_residual'])
    amplitude=(cb-ca)*(a['eta']**2+b['eta']**2)/2
    change=b['Q']-a['Q']
    if not np.isclose(change,amplitude+residual+sum(weights[k] for k in 'ABC'),atol=1.e-12,rtol=0.):
        raise ValueError('zone reconstruction')
    return dict(change=change,chiC=amplitude,eta=factor*(b['eta']-a['eta']),
                zones=weights,sampling=residual)


def rotation_probe(rows, z, weight, start=.4, fixed=None):
    """Test whether -dev(Omega^2) changes the sign of a partial material sum."""
    from scipy.integrate import trapezoid
    turn=[r for r in rows if start-1.e-9<=r['t']<=.475+1.e-9]
    x=np.array([z[r['local_sha']] for r in turn])
    t=np.array([r['t'] for r in turn])
    if not np.allclose(t[[0,-1]],[start,.475],atol=1.e-9,rtol=0.):
        raise ValueError('missing anchors')
    I=np.array([r['moments'][0][1] for r in turn])
    dI=np.array([r['moments'][1:] for r in turn])[:,:,1]
    fav=x[:,0,1]>0
    positive=fav[0] if fixed is None else fixed
    out={}
    for key,ids in [('old',positive),('other',~positive),('up',~positive&fav[-1]),
                    ('stays',~positive&~fav[-1]),('B',np.ones_like(positive))]:
        w=weight*ids
        share=(x[:,0,1]@w)/I
        rho=np.divide(x[:,0,1],x[:,0,0],out=np.zeros_like(x[:,0,1]),where=x[:,0,0]>0)
        def integrate(v):
            return trapezoid(v/I[:,None],x=t,axis=0)
        num=integrate(x[:,1:,1]@w)
        denom=integrate(-share[:,None]*dI)
        intrinsic=integrate((x[:,1:,1]-rho[:,None,:]*x[:,1:,0])@w)
        rates=num+denom
        if key=='B' or (fixed is None and start==.4 and key in ('old','other')):
            name={'B':'B','old':'B_positive_at_040','other':'B_nonpositive_at_040'}[key]
            check=trapezoid([r['derived']['zones'][name]['edot'] for r in turn],x=t,axis=0)
            if not np.allclose(check[:4],rates[:4],atol=1.e-10,rtol=1.e-10) or abs(
                    sum(check)-rates[-1])>1.e-10:
                raise ValueError('cohort and particle mismatch')
        out[key]=dict(count=int(ids.sum()),change=share[-1]-share[0],
                      physical=rates[:4].sum(),partial=rates[[0,2,3]].sum(),
                      projected=rates[-1],cut=rates[-1]-rates[:4].sum(),
                      shape=intrinsic[:4].tolist(),normalization=denom[:4].tolist(),
                      numerator=num[:4].tolist(),sources=rates[:4].tolist())
    out['rotation_reverses_partial']=bool(out['other']['partial']<0<out['other']['physical']
                                        and out['other']['projected']>0 and out['old']['sources'][1]<0)
    return out
