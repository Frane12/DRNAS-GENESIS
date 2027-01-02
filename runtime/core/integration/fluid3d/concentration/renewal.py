"""One weighted Gram matrix for the material strain rate and its four nuisance directions."""
from geometry import Grid,field,sha,save,Path,json,np,NU,kernel,ptr,fft,IJ
from scipy.integrate import simpson,trapezoid
import sys

def norm(root,path,r):
    t,N,a,_=field(path)
    if t!=r['t'] or N!=r['N'] or sha(path.read_bytes())!=r['field_sha']:
        raise ValueError('detached rate')
    g=Grid(a,r['pad'])
    s=np.stack([g.real(b) for b in g.S])
    w=np.stack([g.real(b) for b in g.spin])
    forces=np.empty((2,6,*g.sh))
    q=np.empty(g.sh)
    kernel(root).sources(g.size,ptr(s),ptr(w),ptr(q),ptr(forces))
    del w
    ph=fft.rfftn(q,norm='forward')/g.qfull
    del q
    U=forces.sum(axis=0)
    del forces
    for j,(k,l) in enumerate(IJ):
        U[j]+=fft.irfftn(g.freq[k]*g.freq[l]*ph,s=g.sh,norm='forward',overwrite_x=True)
        U[j]+=g.real(-NU*g.q*g.S[j])
    del ph
    if np.max(abs(U[:3].sum(axis=0)))>1.e-8*(1+np.max(abs(U))):
        raise ValueError('material trace')
    mag=np.sqrt(sum((1 if j<3 else 2)*v*v for j,v in enumerate(s)))
    if abs(np.mean(mag**3)/r['I']-1)>1.e-8:
        raise ValueError('weight')
    weights=np.sqrt(mag/(g.size*r['I'])).ravel()
    gram=np.zeros((5,5))
    for j,b in enumerate(g.S):
        A=np.stack([s[j],*[g.real(1j*k*b) for k in g.k],U[j]]).reshape(5,-1)
        A*=weights
        gram+=(1 if j<3 else 2)*(A@A.T)
    z=np.linalg.lstsq(gram[:4,:4],gram[:4,4],rcond=1e-12)[0]
    v=np.r_[-z,1.]
    return dict(t=t,field_sha=r['field_sha'],gram=gram,fit=z,L2=float(v@gram@v))

def add(root,lane):
    dest=root/'renewal'/lane
    dest.mkdir(exist_ok=True,parents=True)
    for f in sorted((root/'full'/lane).glob('state*.json')):
        target=dest/f.name
        if not target.exists():
            row=norm(root,root/'flow'/lane/(f.stem+'.bin'),json.loads(f.read_bytes()))
            save(target,row)
            print(lane,row['t'],row['L2'],flush=True)

def envelope(rows,controls,rule):
    t=[r['t'] for r in rows]
    B,D,J,leak=[],[],[],[]
    for r in rows:
        a=controls[r['field_sha']]
        L2=a['L2']
        C,M,chi,eta=[r[k] for k in ('C','M','chi','eta')]
        remain=r['E']-rows[-1]['E']
        rate=r['rates']['projected']
        # Bound only the derivative of eta evaluated on the fitted residual.
        # The time path uses the Galerkin rate. Keep its signed difference,
        # including the sampled translation derivative, in a separate term.
        mat=sum(r['rates'][k]['eta'] for k in ('strain','rotation','pressure','viscosity'))
        residual=mat+3*eta*np.dot(a['fit'][1:],a['gram'][0][1:4])
        rem=rate['eta']-residual
        leak.append(remain*C*2*chi*max(eta,0.)*rem)
        B.append(remain*C*max(rate['chi']+chi*rate['logC'],0.))
        D.append(remain**2*C*chi*(1-eta**2)*L2/M)
        J.append(M*C*r['F'])
    B,D,J=(float(rule(f,x=t)) for f in (B,D,J))
    A=(rows[0]['E']-rows[-1]['E'])*rows[0]['C']*rows[0]['F']
    corr=float(rule(leak,x=t))
    return dict(A=A,B=B,D=D,J=J,correction=corr,
                upper=(3*np.sqrt(D)+np.sqrt(A+B+corr+9*D))**2)

if __name__=='__main__':
    for lane in sys.argv[2:]:
        add(Path(sys.argv[1]),lane)
