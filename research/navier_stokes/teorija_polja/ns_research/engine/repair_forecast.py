"""Free-running Galerkin prediction and material quadrature through first records."""
import numpy as np
from scipy import fft
from scipy.special import expit
from scipy.ndimage import map_coordinates
from common import require, save, read
from panel_flow import state, scales, physics
from shell_balance import TAIL_LIMIT
from fluid3d.discovery import uncertainty, signs


def interpolate(a, pos):
    flat = a.reshape(-1,*a.shape[-3:])
    return np.array([map_coordinates(x,pos,mode='grid-wrap',order=3) for x in flat]).reshape(*a.shape[:-3],-1)


def velocity(a,k,lens,point):
    x,J = point
    v = physics.inv(a)
    A = physics.inv(1j*a[:,None]*k)
    loc = x*lens[:,None]*np.array(a.shape[1:])[:,None]/(2*np.pi)
    return interpolate(v,loc), np.einsum('ijp,jkp->ikp',interpolate(A,loc),J)


def evolve(a,point,mesh,nu,lens,h):
    def stage(u,p):
        return physics.rhs(u,*mesh,nu),velocity(u,mesh[0],lens,p)
    def shift(v,p,step):
        return stage(a+step*v,tuple(x+step*y for x,y in zip(point,p)))
    u1,p1=stage(a,point)
    u2,p2=shift(u1,p1,h/2)
    u3,p3=shift(u2,p2,h/2)
    u4,p4=shift(u3,p3,h)
    def rk(x,b,c,d,e):
        return x+h*(b+2*c+2*d+e)/6
    x,J=map(rk,point,p1,p2,p3,p4)
    return physics.project(rk(a,u1,u2,u3,u4),*mesh), (x%(2*np.pi/lens[:,None]),J)


def local(a,mesh,lens,pos,nu):
    # Retain ALL quadratic modes for the pressure Hessian and discarded acceleration.
    shape=np.array(a.shape[1:])
    K=(shape-1)//3
    N=tuple(fft.next_fast_len(4*i+1) for i in K)
    f=[np.rint(fft.fftfreq(n)*n) for n in N]
    kn=np.array(np.meshgrid(*f,indexing='ij'))
    k=kn*lens[:,None,None,None]
    q=(k*k).sum(0)
    keep=(abs(kn)<=K[:,None,None,None]).all(0)
    U=np.zeros((3,*N),complex)
    U[:,keep]=a[:,mesh[2]]
    grad=lambda b: physics.inv(1j*b[:,None]*k)
    A=grad(U)
    ph=physics.fft(np.einsum('ij...,ji...->...',A,A))/np.maximum(q,1)
    ph[0,0,0]=0
    H=physics.inv(-k[:,None]*k*ph)
    full=-physics.fft(np.einsum('ij...,j...->i...',A,physics.inv(U)))-1j*k*ph
    residual=grad(-full*~keep)
    loc=pos*lens[:,None]*np.array(N)[:,None]/(2*np.pi)
    def at(v):
        return np.moveaxis(interpolate(v,loc),-1,0)
    return at(A),at(H),at(grad(-nu*q*U)),at(residual)


def measure(tensors, J, weights, tau=.15):
    A,H,visc,projection=tensors
    sym=lambda x:(x+x.transpose(0,2,1))/2
    curl=lambda x:np.stack([x[:,2,1]-x[:,1,2],x[:,0,2]-x[:,2,0],x[:,1,0]-x[:,0,1]],axis=1)
    dot=lambda a,b:np.einsum('ni,ni->n',a,b)
    mv=lambda a,b:np.einsum('nij,nj->ni',a,b)
    S,w=sym(A),curl(A)
    m=dot(w,w)
    F=mv(S,w)
    P=dot(w,F)
    eig,E=np.linalg.eigh(S)
    ev=np.exp((eig-eig[:,2:])/tau)
    f=eig[:,2]+tau*np.log(ev.sum(1))
    rho=(E*(ev/ev.sum(1,keepdims=True))[:,None,:])@E.transpose(0,2,1)
    B=m*f
    moving=expit(2.5*(P/np.sqrt(np.mean(P*P)+1e-24)-.75))
    if weights is None:
        weights=moving.copy()
    # D_t(P-B) at each particle. No separate mixed term on top of full viscosity.
    def repair(G):
        g=curl(G)
        return (2*dot(g,F)+dot(w,mv(sym(G),w))-2*f*dot(w,g)
                -m*np.einsum('nij,nij->n',rho,sym(G)))
    iso=np.trace(H,axis1=1,axis2=2)[:,None,None]*np.eye(3)/3
    parts=np.array([repair(G) for G in (-A@A,-H+iso,-iso,visc,projection)])
    require(np.max(abs(parts[2])) < 1e-9*max(1.,np.max(abs(parts))), 'isotropic direct repair')
    det=np.linalg.det(np.moveaxis(J,-1,0))
    def weighted(x):
        return float(np.mean(weights*x))
    scale=weighted(B)
    return dict(capacity=scale, deficit=weighted(B-P), signed_rates=(parts@weights/len(weights)).tolist(),
                material_volume=weighted(det), jacobian_error=float(np.max(abs(det-1))),
                selector_volume=float(moving.mean()), recruited=float(np.mean(np.maximum(moving-weights,0))),
                lost=float(np.mean(np.maximum(weights-moving,0))),
                selector_deficit=float(np.mean(moving*(B-P))),
                recruited_deficit=float(np.mean(np.maximum(moving-weights,0)*(B-P))),
                lost_deficit=float(np.mean(np.maximum(weights-moving,0)*(B-P))),
                peak_label=int(np.argmax(m))),weights


def simulate(spec, shape, h, stop, path):
    mesh,edge,lens,a=state(spec,shape)
    nu=spec['nu']
    # Same physical labels across grids. No restarts, including at a doubling.
    labels=(8,12,8)
    x=np.indices(labels,dtype=float).reshape(3,-1)*(2*np.pi/(lens*np.array(labels)))[:,None]
    point=(x,np.repeat(np.eye(3)[:,:,None],x.shape[1],axis=2))
    weights=None
    rows=[]
    for i in range(round(stop/h)+1):
        z,tail=scales(a,mesh,edge)
        stats,weights=measure(local(a,mesh,lens,point[0],nu),point[1],weights)
        rows.append(dict(t=i*h,Z=z,tail=tail,**stats))
        if i<round(stop/h):
            a,point=evolve(a,point,mesh,nu,lens,h)
    save(path,dict(spec=spec,shape=shape,h=h,labels=labels,weights=weights.tolist(),rows=rows))


def integrate(rows):
    t=np.array([r['t'] for r in rows])
    rates=np.array([r['signed_rates'] for r in rows])
    total=np.sum(np.diff(t)[:,None]*(rates[1:]+rates[:-1])/2,axis=0)
    a,b=rows[0],rows[-1]
    require(abs(b['selector_volume']-a['selector_volume']-b['recruited']+b['lost'])<1e-12,
            'recruitment volume accounting')
    return dict(geometry=float(total[0]),pressure=float(total[1]+total[2]),
                viscous=float(total[3]),projection=float(total[4]),
                material_volume_change=b['material_volume']-a['material_volume'],
                selector_volume_change=b['selector_volume']-a['selector_volume'],
                recruited=b['recruited'],lost=b['lost'],
                selection_effect=b['lost_deficit']-b['recruited_deficit'],
                closure=float(a['deficit']-b['deficit']-total.sum()),
                same_matter_repair=a['deficit']-b['deficit'],
                moving_repair=a['selector_deficit']-b['selector_deficit'])


def summarize(paths):
    data={name:read(p)['rows'] for name,p in paths.items()}
    # Observations are aligned to the prediction clock. Never compare two different hit times.
    times=[r['t'] for r in data['forecast']]
    curves={}
    for name,rows in data.items():
        stride,rem=divmod(len(rows)-1,len(times)-1)
        require(not rem and stride>=1 and np.allclose([r['t'] for r in rows[::stride]],times,
                                                     rtol=0,atol=1e-12),'record time mismatch')
        curves[name]=rows[::stride]
    records=[]
    for level in (2,4):
        hits={k:next((i for i,r in enumerate(seq) if r['Z']>=level*seq[0]['Z']),None)
              for k,seq in curves.items()}
        hit_times={k:times[v] if v is not None else None for k,v in hits.items()}
        if any(v is None for v in hits.values()):
            records.append(dict(level=level,status='UNKNOWN',first_hits=hit_times))
            continue
        i=hits['base']
        matched={k:integrate(seq[:i*((len(seq)-1)//(len(times)-1))+1]) for k,seq in data.items()}
        errors={}
        for key in ('geometry','pressure','material_volume_change','recruited'):
            value=matched['base'][key]
            values=np.array([matched[k][key] for k in ('base','time','space')])
            spread=float(uncertainty(values))
            votes=signs(values,spread)
            errors[key]=dict(prediction_error=matched['forecast'][key]-value,
                             resolution_spread=spread,
                             resolved_sign=int(votes[0]) if np.all(votes==votes[0]) else 0)
        records.append(dict(level=level,t=times[i],first_hits=hit_times,integrals=matched,
                            errors=errors,status='SAMPLED_ONLY'))
    tail={k:max(r['tail'] for r in v) for k,v in data.items()}
    if max(tail.values())>TAIL_LIMIT:
        for record in records:
            record['status']='REFINE'
            for item in record.get('errors',{}).values():
                item['resolved_sign']=0
    return dict(records=records,max_tail=tail,reset=False,scope='PERIODIC_PARTICLE_QUADRATURE',
                max_jacobian_error={k:max(r['jacobian_error'] for r in v) for k,v in data.items()})


def schedule(spec):
    strong=spec['epsilon']==.15
    prediction,base,space=((16,48,16),(18,60,18),(22,72,22)) if strong else (
        (12,30,12),(16,36,16),(18,48,18))
    stop=3.2 if spec['nu']==.005 else (2.16 if strong else 2.4)
    return dict(forecast=(prediction,.04),base=(base,.02),time=(base,.01),space=(space,.02)),stop


def run(folder, spec):
    folder.mkdir()
    paths={}
    lanes,stop=schedule(spec)
    # The entire forecast is output before observing even the first reference step.
    for name,(shape,h) in lanes.items():
        paths[name]=folder/(name+'.json')
        print('REPAIR',folder.name,name,flush=True)
        simulate(spec,shape,h,stop,paths[name])
    result=summarize(paths)
    save(folder/'result.json',result)
    return result
