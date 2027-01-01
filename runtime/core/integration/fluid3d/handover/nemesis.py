"""Finite equal-E,Z adversaries. No payoff affects the free dynamics."""
from observe import (np, dns, json, dot, need, norm, sha, save, read, Stage, Mesh, mv, sym,
                     moment, avg, safe, zones, Path, sys, time)
from evolve import WORST, run, write
from pressure import padded, symbols
from scipy import fft
from scipy.optimize import minimize

# Frozen before sampling. The sign reversal and a coherent helical bias are
# distinct from the independent phase perturbations on real Fourier pairs.
DESIGN=[(0.,0.,1),(.12,-.15,1),(.22,.35,1),(.48,-.4,1),(.65,.1,1),
        (.88,.65,1),(1.2,-.55,1),(1.9,.4,1),(.2,0.,-1),(0.,0.,-1)]
TARGETS=['longest_regeneration','axis_travel','other_positive','brake_tilt_then_gain',
         'doublings','peak_ratio','scalar_miss','local_brake','adverse_pressure']


def marker(g,a):
    W=g.curl(a)
    A=1j*a[:,None]*g.k
    w=g.real(W)
    P=dot(w,mv(g.gradient(a),w))
    x0=np.array(np.unravel_index(P.argmax(),g.shape))*g.period/g.shape
    def target(x):
        b=g.point(np.vstack((W,A.reshape(9,-1))),x[:,None]).ravel()
        return -b[:3]@b[3:].reshape(3,3)@b[:3]
    fit=minimize(target,x0,method='BFGS',options={'maxiter':60})
    need(fit.fun<=target(x0)+1e-7,'lost initial production maximum')
    return (fit.x%g.period).tolist()


def generate(root):
    root.mkdir(exist_ok=True,parents=True)
    g=Mesh((24,)*3,[1.]*3)
    a,meta=dns.load_ic(WORST/'ic/opt09.npz',g)
    target=np.bincount(g.q.astype(int),weights=g.weight*dot(a,a.conj()).real)
    names=[]
    for i,(sigma,spin,sign) in enumerate(DESIGN):
        rng=np.random.default_rng(58677584+i)
        phase=np.angle(g.hat(rng.normal(size=g.shape)))
        b=a+spin*g.curl(a)*np.sqrt(g.invq)
        b=dns.shell_retract(g,sign*b*np.exp(1j*sigma*phase),target,g.q.astype(int))
        E,Z=dns.moments(g,b)
        err=norm(b-g.hat(g.real(b)))
        need(err<1e-13 and abs(E-.5)<1e-12 and abs(Z-meta['Z'])<1e-12,'infeasible field')
        path=root/f'phase-{i:02}.npz'
        pos=marker(g,b) if i else meta['marker']
        record=dict(marker=pos,phase=sigma,helical_bias=spin,sign=sign,E=E,Z=Z,
                    helicity=dns.inner(g,b,g.curl(b)),seed=58677584+i)
        if path.exists():
            c,old=dns.load_ic(path,g)
            need(old==record and norm(c-b)<1e-13,'inconsistent adversary')
        else:
            dns.save_ic(path,g,b,record)
        names.append(path)
    return names


def probe(g,state,nu,marker_x):
    gp=padded(g)
    a=state[:3]
    w=gp.real(g.curl(a))
    A=gp.gradient(a)
    s=mv(A,w)
    p=dot(s,w)
    m=dot(w,w)
    z,_=zones(gp.real(state[3]))
    q=fft.rfftn(np.einsum('ij...,ji...->...',A,A))
    Hw=np.zeros_like(w)
    for i,j,t in symbols(gp):
        h=fft.irfftn(q*t,s=gp.shape)
        Hw[i]+=h*w[j]
        if i!=j:
            Hw[j]+=h*w[i]
    G=-dot(w,Hw)
    tilt=-2*dot(s-w*safe(p,m),Hw)
    hit=(G<0)&(tilt>0)
    st=Stage(g,a,nu)
    C=moment(g,st.w,st.w)/2
    rate=moment(g,st.w,g.curl(st.R))
    wn=g.point(st.w,marker_x[:,None]).ravel()
    An=g.point((1j*a[:,None]*g.k).reshape(9,-1),marker_x[:,None]).reshape(3,3)
    return dict(P=p.mean(),zonal=avg(z,p),pressure=G.mean(),turn=tilt.mean(),
                joint=avg(z,tilt*hit),braking=avg(z,-G*hit),G=C,rate=rate,
                marker_P=wn@An@wn,projection=st.derivatives[1]+2*nu*dns.inner(g,a*g.q,st.R*g.q)
                -np.mean(dot(s,s)+G+nu*(2*dot(gp.real(-g.q*st.w),s)+dot(w,mv(gp.gradient(-g.q*a),w)))))


def scores(rows):
    x=[r for r in rows if r['t']<=next((z['t'] for z in rows if z['tail']>.08),1e3)-1.e-9]
    need(len(x)>=2,'no resolved prefix')
    v=lambda name:np.array([d[name] for d in x])
    t=v('t')
    dt=np.diff(t)
    Z=v('Z')
    rate=v('rate')
    eig,axis=np.linalg.eigh(v('G'))
    e=axis[:,:,-1]
    theta=np.arccos(np.clip(abs(dot(e[1:].T,e[:-1].T)),0,1))
    gap=(eig[:,-1]-eig[:,-2])>1.e-5*Z
    streak=longest=0.
    for h,dp,dz in zip(dt,np.diff(v('P')),np.diff(Z)):
        streak=streak+h if dp>0 and dz>0 else 0.
        longest=max(longest,streak)
    # A time-ordered co-occurrence, never a causal estimate.
    later=np.maximum(np.diff(v('zonal'),axis=0),0)
    opportunity=np.sum(dt[:,None]*(v('joint')[:-1]>0)*later)
    tr=np.trace(rate,axis1=1,axis2=2)
    return dict(longest_regeneration=longest,axis_travel=np.sum(theta*gap[1:]*gap[:-1]),
                other_positive=np.trapezoid(np.maximum(0,v('zonal')[:,1:]).sum(1),t),
                brake_tilt_then_gain=opportunity,doublings=int(np.floor(np.log2(max(Z)/Z[0]))),
                peak_ratio=max(Z)/Z[0],local_brake=max((np.linalg.eigvalsh(r)[0] for r,b in
                    zip(rate,v('marker_P')) if b<0),default=0.),
                scalar_miss=np.max(abs(np.linalg.eigvalsh(rate)-tr[:,None]/3)),
                adverse_pressure=max(-v('pressure')),through=t[-1],steps=len(x)-1)


def report(root,out):
    out.mkdir(exist_ok=True,parents=True)
    panel={}
    for ic in generate(root/'challengers'):
        folder=root/ic.stem
        rows=run(folder,ic,32,dt=.01,cfl=1.1,threads=1,cloud=7)
        dst=out/(ic.stem+'.json.gz')
        if not dst.exists():
            g=Mesh((32,)*3,[1.]*3)
            measurements=[]
            for row in rows:
                with np.load(folder/row['path']) as data:
                    measurements.append(dict(**row,**probe(g,data['u'],1e-4,data['x'][0])))
            save(dst,dict(design=sha(Path(__file__)),field=sha(ic),meta=json.loads(str(np.load(ic)['meta'])),
                          rows=measurements))
        recorded=read(dst)
        need(recorded['design']==sha(Path(__file__)) and recorded['field']==sha(ic),'changed panel')
        panel[ic.stem]=scores(recorded['rows'])
    leaders={key:max(panel,key=lambda a:panel[a][key]) for key in TARGETS}
    save(out/'rank.json.gz',dict(status='REFINE',scores=panel,leaders=leaders,proof=False))
    return leaders


if __name__=='__main__':
    root=Path(sys.argv[1])
    print(report(root,root/'results'/'nemesis'))
