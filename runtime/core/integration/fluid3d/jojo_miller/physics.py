"""JOJO/Miller node. All quantities use one immutable RK state."""
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'handover'))
from evolve import dns, np, need, norm, sha, json, time, run, WORST
from observe import matrix, moment, cross, dot, mv, Mesh, Stage, zones, save, read
from particles import gather

FORCES=('advection','pressure','viscosity','projection','label_transport')


def curvature(f):
    def dd(l,h):
        y=(f-l)/(h-l)
        return np.where((y>0)&(y<1),6*(1-2*y)/(h-l)**2,0.)
    c=dd(.72,.97)
    n=dd(.24,.66)
    return np.array([c,n-c,-n])


def band(g,s,mu,prev):
    # Miller radial scale squared, both moments in the same normalization.
    q=g.q
    density=g.weight*dot(s.w,s.w.conj()).real/2
    z=density.sum()
    need(z>0,'zero enstrophy')
    center=float(q@density/z)
    select=lambda a:(q>=a/4)&(q<4*a)
    mask=select(center)
    b=s.a*mask
    U=g.real(b)
    W=s.omega
    w=g.real(s.w*mask)
    V=s.u-U
    v=W-w
    def work(h):
        return moment(g,s.w*mask,g.curl(g.project(g.hat(h))))
    own=work(cross(U,w))
    incoming=work(cross(U,v)+cross(V,w))
    external=work(cross(V,v))
    visc=moment(g,s.w*mask,-s.nu*q*s.w)
    total=moment(g,s.w*mask,g.curl(s.R))
    G=moment(g,s.w*mask,s.w)/2
    old=mask if prev is None else select(prev)
    # Exact endpoint change due to moving the mask, priced at the new state.
    jump=G-moment(g,s.w*old,s.w)/2
    return dict(center2=center,lower=np.sqrt(center)/2,upper=2*np.sqrt(center),
                modes=int(g.weight[mask].sum()),G=G,self=own,mixed=incoming,
                outside_pair=external,viscous=visc,rate=total,
                residual=total-own-incoming-external-visc,boundary=jump,
                local=np.stack([matrix(mu,w,w)/2,matrix(mu,w,v),matrix(mu,v,v)/2]),
                edge=density[g.edge&mask].sum()/max(density[mask].sum(),np.finfo(float).tiny),
                upper_cut=bool(4*center>np.min(g.K*g.lens)**2),
                tail=density[g.edge].sum()/z)


def node(g,u,x,x0,nu,prev=None):
    s=Stage(g,u[:3],nu)
    w=s.omega
    f=g.real(u[3])
    mu,dm=zones(f)
    spectral=band(g,s,mu,prev)
    ft=-g.real(1j*dot(g.k,g.hat(s.u*f)))
    mt=dm*ft
    wt=g.real(g.curl(s.R))
    G=matrix(mu,w,w)/2
    B=matrix(mu,w,wt)+matrix(mt,w,w)/2
    # Fixed-grid time derivatives of a material integral. Retain all label terms.
    H0=matrix(mu,wt,wt)+2*matrix(mt,w,wt)
    lap=-nu*g.q
    adv=s.adv
    pressure=-1j*g.k*s.pressure
    projection=s.N-adv-pressure
    blocks=[]
    for r in (adv,pressure,lap*s.a,projection):
        dr=g.real(r)
        rot=g.real(g.curl(r))
        second=g.curl(g.hat(cross(dr,w)+cross(s.u,rot))+lap*r)
        ftt=-g.real(1j*dot(g.k,g.hat(dr*f)))
        blocks.append([matrix(mu,w,rot),
                       matrix(mu,w,g.real(second))+matrix(mu,wt,rot)
                       +2*matrix(mt,w,rot)+matrix(dm*ftt,w,w)/2])
    ftt0=-g.real(1j*dot(g.k,g.hat(s.u*ft)))
    mtt=dm*ftt0+curvature(f)*ft**2
    blocks.append([matrix(mt,w,w)/2,matrix(mtt,w,w)/2])
    forces=np.array(blocks)
    # Independent second derivative using the unsplit tangent.
    rt=g.real(s.R)
    f2=-g.real(1j*dot(g.k,g.hat(rt*f+s.u*ft)))
    H=H0+matrix(mu,w,g.real(g.curl(s.tangent)))+matrix(dm*f2+curvature(f)*ft**2,w,w)/2
    # Same particle IDs, initially weighted in the seed cube. The cube complement
    # cannot be extrapolated to the entire outside zone.
    sample=gather(g,x[1:],6)
    pw=np.array([sample(y) for y in w])
    local=zones(np.prod(np.cos((x0[1:]-x0[0])*g.lens/2)**8,axis=1))[0]
    cloud=matrix(local,pw,pw)*(2.4**3/np.prod(g.period))/2
    ids=sample(f)
    tag=zones(ids)[0]
    return dict(G=G,B=B,H=H,forces=forces,band=spectral,cloud=cloud,
                label_mae=np.mean(abs(tag-local),axis=1),volume=mu.mean(axis=(1,2,3)),
                Zdd=s.derivatives[1],direct=moment(g,s.w,g.curl(s.R)),
                projection=norm(projection),knot_distance=min(np.min(abs(f-y)) for y in (.24,.66,.72,.97)),
                pressure_op=norm(g.project(adv)-adv-pressure))


def measure(folder,dest,limit=None):
    spec=json.loads((folder/'run.json').read_text())
    opt=spec['spec']
    g=Mesh((opt['N'],)*3,opt['lens'])
    x0=np.load(folder/'000.npz')['x']
    dest.mkdir(parents=True,exist_ok=True)
    prev=None
    for i,r in enumerate(spec['rows'][:limit]):
        path=folder/r['path']
        need(sha(path)==r['sha256'],'snapshot changed')
        out=dest/f'{i:03}.json.gz'
        if out.exists():
            d=read(out)
            need(d['snapshot']==r['sha256'] and d['code']==sha(Path(__file__)) and
                 d['prev']==prev and d['t']==r['t'],'stale node')
        else:
            start=time.monotonic()
            with np.load(path) as a:
                d=node(g,a['u'],a['x'],x0,opt['nu'],prev)
            save(out,dict(t=r['t'],snapshot=r['sha256'],code=sha(Path(__file__)),prev=prev,**d))
            print(folder.name,i,round(time.monotonic()-start,2),round(d['band']['tail'],6),
                  norm(d['forces'][:,1].sum(0)-d['H']),flush=True)
        prev=d['band']['center2']


if __name__=='__main__':
    base,root=map(Path,sys.argv[1:3])
    for name in sys.argv[3:]:
        measure(base/name,root/name/'nodes')
