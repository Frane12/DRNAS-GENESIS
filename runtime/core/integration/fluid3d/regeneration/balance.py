"""Linear signed sources, including the moving normalization of material receivers."""
from flow import NU,sha,Path,json
import numpy as np
from scipy.integrate import simpson,trapezoid

FORCES=['strain','rotation','pressure','viscosity','transport','cut']
ZONES=['A','B','C','B_positive_at_040','B_nonpositive_at_040']
def ordered(values,transport):
    # The projected total is a reference derivative, never a further force.
    v=np.concatenate((values[:4],transport[None]),axis=0)
    return np.concatenate((v,(values[4]-v.sum(axis=0))[None]),axis=0)

def state(r,local):
    raw=np.array(r['moments'])
    Z,I,m=raw[0,:3]
    H=np.array(r['H'])
    chi=3*np.cbrt(np.linalg.det(H))/H.trace()
    C=I**(2/3)/Z
    eta=m/I
    e=max(eta,0.)
    F=chi*e**2
    # Scalar integrals of material transport vanish. For H use the full
    # Eulerian Gram derivative minus the four material contractions.
    adv=np.array([0.,0.,0.,raw[-1,3]-raw[1:5,3].sum()])
    v=ordered(raw[1:],adv)
    z,i,p,ch=v.T
    dc=C*(2*i/(3*I)-z/Z)
    de=(p-eta*i)/I
    df=ch*e**2+2*chi*e*de
    R=dc*F+C*df
    zones={}
    for key,b in local.items():
        b=np.array(b)
        iz,mz=b[0,1:]
        rates=ordered(b[1:],np.zeros(3))
        # Local numerators are transported with the label. There is no
        # transport term in eta_z. Cut includes interpolation of the receiver.
        ez=mz/I
        f=iz/I
        edot=(rates[:,2]-ez*i)/I
        fdot=(rates[:,1]-f*i)/I
        shape=(rates[:,2]-mz*rates[:,1]/iz)/iz
        zones[key]=dict(eta=ez,f=f,shape=mz/iz,edot=edot,fdot=fdot,
                         shape_dot=shape,numerator=rates[:,2]/I,normalizer=-ez*i/I)
    rest=de-sum(zones[k]['edot'] for k in ('A','B','C'))
    return dict(t=r['t'],E=r['E'],Z=Z,M=2*NU*Z,I=I,C=C,chi=chi,eta=eta,
                F=F,Q=C*F,R=R,dc=dc,de=de,ch=ch,df=df,tail=r['tail'],
                event=r['event'],zones=zones,rate_residual=rest,
                sample_residual=eta-sum(zones[k]['eta'] for k in ('A','B','C')))

def measure(folder,labels,positive):
    weights=labels['weights']
    tag=labels['labels']
    W=np.stack([weights*mask for mask in (tag==0,tag==1,tag==2,
                  (tag==1)&positive,(tag==1)&~positive)])
    out=[]
    for f in sorted(folder.glob('state*.json')):
        r=json.loads(f.read_text())
        arr=f.with_suffix('.npy')
        if r['local_sha']!=sha(arr.read_bytes()):raise ValueError('particle hash')
        moments=np.load(arr,allow_pickle=False)
        local=dict(zip(ZONES,np.einsum('an,bcn->abc',W,moments,optimize=True)))
        r.update(local=local,derived=state(r,local))
        out.append(r)
    return out

def window(d,a,b):
    return [r for r in d if a-1e-10<=r['t']<=b+1e-10]

def groups(d):
    hits={r['event']:i for i,r in enumerate(d) if r['event']}
    if d[0]['t']==0:hits[0]=0
    for j in sorted(hits):
        if j-1 in hits:yield 'R'+str(j),d[hits[j-1]:hits[j]+1]
    yield 'turn',window(d,.4,.475)
    yield 'return',window(d,.4,d[hits[3]]['t'])
    yield 'all',d

def integral(d):
    t=np.array([r['t'] for r in d])
    E,Z,M,Q,R=[np.array([r[k] for r in d]) for k in ('E','Z','M','Q','R')]
    mu=E[:-1]-E[1:]
    if min(np.diff(t))<=0 or min(mu)<=0:raise ValueError('clock')
    net=R.sum(axis=1)
    w=E-E[-1]
    start=w[0]*Q[0]
    clip=lambda x:np.maximum(x,0.)
    def pair(rule):
        def sumt(v):return rule(v,x=t,axis=0)
        return dict(J=sumt(M*Q),direct=sumt(M*Q)/sumt(M),
                    signed=start+sumt(w*net),net=start+sumt(w*clip(net)),
                    separate=start+sumt(w*clip(R).sum(axis=1)),
                    physical=start+sumt(w*R[:,:5].sum(axis=1)),
                    sources=sumt(w[:,None]*R),energy_residual=sumt(M)-w[0],
                    B_sources=sumt(np.stack([r['zones']['B']['edot'] for r in d])),
                    eta_sources=sumt(np.stack([r['de'] for r in d])))
    # Time cancellation before clipping: integrate the complete signed R
    # inside each cell and only then charge its positive remainder.
    cells=.5*np.diff(t)*(w[1:]*net[1:]+w[:-1]*net[:-1])
    return dict(times=t[[0,-1]],start=start,stieltjes=mu@((Q[1:]+Q[:-1])/2),
                max_tail=max(r['tail'] for r in d),cell=start+clip(cells).sum(),
                trap=pair(trapezoid),simpson=pair(simpson))

def table(seq):
    return {k:integral(chunk) for k,chunk in groups([r['derived'] for r in seq])}
