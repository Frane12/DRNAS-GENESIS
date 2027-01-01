"""Finite designs. Screening, calibration data and untouched transfer families are disjoint."""
import numpy as np
from .flow import Mesh, Stage, need, cross

BETA = 0.48996132305563544
ROLES = ('base','time','space')
DT = .02
H = .04
CAUTION = .01
OBLIQUE = np.sqrt([3.,2.,6.])
CONTROL = dict(family='unmix',epsilon=.002,beta=4.,phase=0.,ratio=1,nu=.0005,spin=1)
BLIND = (
    dict(family='cells',nu=.09),
    dict(family='weave',nu=.035),
    dict(family='linked',nu=.065))
QUESTIONS = {
    'recross': 'Falling E prevents full high-band recovery',
    'repeat': 'Two successive high-band recrosses are impossible',
    'direction': 'Nonpositive trace of a band response rules out directional gain',
    'ladder': 'Enstrophy records cannot climb successive radial thresholds',
    'refeed': 'Nonpositive total Z rate rules out positive high-band input after viscosity',
}


def design(spec):
    if spec['family']=='unmix':
        return (12,96,12),(16,144,16),250
    return (16,16,16),(22,22,22),20


def setup(spec,shape):
    lens = OBLIQUE if spec['family']=='unmix' else np.ones(3)
    g = Mesh(shape,lens)
    x,y,z = g.phase
    f = spec['family']
    sin,cos = np.sin,np.cos
    if f=='unmix':
        e,p,b = spec['epsilon'],spec['phase'],spec['beta']
        q = spec['ratio']
        u = [sin(y)+e*cos(z+p), e*(sin(x+p)+spec['spin']*sin(q*z)),
             sin(x+b*sin(y)+p)+e*sin(q*y+x-p)]
        if spec==CONTROL:
            u[2] = sin(x+b*sin(y))
    elif f=='cells':
        u = [sin(x)*cos(y)*cos(z),cos(x)*sin(y)*cos(z),-2*cos(x)*cos(y)*sin(z)]
    elif f=='weave':
        u = [sin(y+z)+.27*cos(y-2*z),cos(x-z)+.43*sin(x+z),sin(x+y)-.2*cos(x-y)]
    elif f=='linked':
        u = [cos(y)+.35*sin(y)*sin(z),sin(z)+.19*cos(x+z),cos(x)+.3*sin(x)*cos(y)]
    else:
        need(f=='polarized','unknown family')
        # Re(e^{ikx} (e1+i*s*e2)), i k × h = s |k| h.
        u = np.zeros_like(g.phase)
        for i,k in enumerate(((1,1,0),(0,1,1),(1,0,-1),(spec['ratio'],1,0))):
            direction = np.array(k)/np.linalg.norm(k)
            e1 = np.cross(direction,[0.,0.,1.])
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(direction,e1)
            phase = np.einsum('i,i...->...',direction*np.linalg.norm(k),g.phase)+spec['phase']*(i+1)
            sign = spec['spin'] if i%2 else 1
            u += (1 if i<3 else spec['epsilon'])*(e1[:,None,None,None]*cos(phase)
                                                   -sign*e2[:,None,None,None]*sin(phase))
    a = g.project(g.hat(np.array(u)))
    a[:,g.q==0] = 0
    if f!='unmix':
        a /= np.sqrt(np.sum(g.weight*abs(a)**2))
    need(np.max(abs((a*g.k).sum(0)))<1e-12,'initial divergence')
    return g,a


def candidates(round_id):
    rng = np.random.default_rng(42000+round_id)
    for i in range(4):
        yield dict(family='unmix',epsilon=[.001,.003,.006,.012][i],
                   beta=float(rng.uniform(2.6,4.2)),ratio=1+i%2,
                   phase=float(rng.uniform(-np.pi,np.pi)),spin=(-1)**i,
                   nu=[.0003,.0007,.001,.002][i])
    for i in range(6):
        yield dict(family='polarized',epsilon=float(rng.uniform(.15,.95)),ratio=1+i//2,
                   phase=float(rng.uniform(-np.pi,np.pi)),spin=(-1)**i,nu=[.005,.02,.08][i//2])


def advance(s,h,order=4):
    """Velocity-only free simulation. No labels or later true states are inputs."""
    g,a,nu = s.g,s.a,s.nu
    r = s.R
    b = Stage(g,a+h*r/2,nu).R
    if order==2:
        return Stage(g,g.project(a+h*b),nu)
    c = Stage(g,a+h*b/2,nu).R
    d = Stage(g,a+h*c,nu).R
    return Stage(g,g.project(a+h*(r+2*b+2*c+d)/6),nu)


def screen(spec):
    """A low-resolution trajectory ranks opponents. Its scores never settle a claim."""
    long = spec['family']=='unmix'
    g,a = setup(spec,(10,48,10) if long else (16,)*3)
    s = Stage(g,a,spec['nu'])
    data = []
    for i in range(126 if long else 11):
        G = s.masses[1]
        z = np.trace(G,axis1=-2,axis2=-1)
        R = g.pair(s.w,g.curl(s.R))
        r = np.trace(R,axis1=-2,axis2=-1)
        trace_loss = r<=0
        pos = np.linalg.eigvalsh(R[trace_loss])[:,-1].max(initial=0.)
        data.append([z.sum(),z[2:].sum(),r.sum(),r[2:].sum(),pos,
                     (g.weight*g.edge*abs(s.w)**2).sum()/(2*z.sum()),
                     (g.weight*(s.w.conj()*s.a).real).sum(),*z])
        if i+1<(126 if long else 11):
            s = advance(s,H)
    data = np.array(data)
    z,high,dz,dh,directional,tail,helicity = data.T[:7]
    tails = np.cumsum(data[:,7:][:,::-1],axis=1)[:,::-1]
    # Require a preceding loss. A large growth factor from a nearly empty band is not a return.
    peaks = np.maximum.accumulate(high)
    depth = peaks-high
    future = np.maximum.accumulate(high[::-1])[::-1]
    score = np.where(depth>.02*z[0],(future-peaks+depth)/z[0],0.)
    factors = np.max(tails,axis=0)/np.maximum(.05*z[0],tails[0])
    records = np.floor(np.log2(np.maximum(1.,factors)))
    from .jojo import cycles
    returns = [e for e in cycles(high,z[0]) if e['recross'] is not None]
    return dict(spec=spec,tail=float(tail.max()),helicity=float(helicity[0]),
                scores=dict(recross=float(score.max()),repeat=len(returns)+float(score.max())/10,
                    direction=float(directional.max()/z[0]),
                    refeed=float(np.where(dz<=0,dh,0).max(initial=0.)/z[0]),
                    ladder=float(records.sum()+np.max(high)/z[0])),
                initial_high=float(high[0]),low=float(high.min()),end=float(high[-1]),
                sampled_record_counts=records.astype(int).tolist())


def forecast(spec):
    """Free RK2 velocity path and two scalar predictions integrated from t=0 only."""
    base,_,steps = design(spec)
    g,a = setup(spec,base)
    s = Stage(g,a,spec['nu'])
    initial = [float(np.trace(s.masses[1].sum(0))),s.derivatives[0]]
    paths = {key:[initial] for key in ('R0','slope')}
    previous = None
    for _ in range(steps//2):
        second = s.derivatives[1]
        change = 0. if previous is None else second-previous
        for key,beta in [('R0',0.),('slope',BETA)]:
            z,dz = paths[key][-1]
            # Integrate linear acceleration whose mean is second+beta*change.
            paths[key].append([z+H*dz+H**2*(second/2+beta*change/3),
                               dz+H*(second+beta*change)])
        s = advance(s,H,order=2)
        previous = second
    return dict(spec=spec,step=H,initial_only=True,integrator='autonomous RK2',
                predictions=paths)
