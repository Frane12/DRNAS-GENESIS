"""Low-cost whole-clock observations plus independent spatial controls."""
from measure import *
import ctypes as ct
from geometry import ptr, kernel,matrix,ratios,IJ
from scipy import fft

def light(root,path,nq=None):
    t,N,a,x=field(path)
    K=a.shape[-1]-1
    n=N if nq is None else nq
    j=np.arange(-K,K+1)
    k=np.ix_(j,j,np.arange(K+1))
    q=sum(i*i for i in k)
    w=np.where(k[2]==0,1.,2.)
    energy=np.sum(abs(a)**2,axis=0)*w
    H=matrix([np.sum(energy*q*k[i]*k[l])*.5 for i,l in IJ])
    A=matrix([np.sum(energy*k[i]*k[l]) for i,l in IJ])
    def real(b):
        temp=np.zeros((n,n,n//2+1),complex)
        temp[j[:,None]%n,j[None,:]%n,:K+1]=b
        return fft.irfftn(temp,s=(n,)*3,norm='forward',overwrite_x=True)
    s=np.empty((6,n,n,n))
    for ix,(i,l) in enumerate(IJ):
        s[ix]=real(.5j*(k[i]*a[l]+k[l]*a[i]))
    buf=np.zeros(11)
    kernel(root).moments(n**3,ptr(s),ptr(s),0,ptr(buf))
    base=buf/n**3
    d=ratios(base,[],H,[])
    # Independent interpolation on the native cube, order-eight periodic stencil
    z=np.load(root/'flow/labels.npz')
    mass=z['weights']
    W=np.stack([mass*(z['labels']==i) for i in range(3)])
    vals=np.empty((6,len(x)))
    ip=kernel(root).sample8
    ip.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p]
    ip.restype=None
    ip(n,len(x),ptr(x),ptr(s),ptr(vals))
    S=matrix(vals).transpose(2,0,1)
    intensity=np.sum(S*S,axis=(1,2))
    zones=dict(Z=W@intensity,I=W@intensity**1.5,T=W@np.linalg.det(S),
              Knum=np.einsum('an,nij,njk->aik',W*np.sqrt(intensity),S,S,optimize=True))
    kin=(((a*w).reshape(3,-1)@a.reshape(3,-1).conj().T).real)/2
    return dict(**d,t=t,N=N,H=H,A=A,kinetic=kin,E=energy.sum()/2,zones=zones,
                pad=n,m=3*np.cbrt(max(np.linalg.det(A),0)),field_sha=sha(path.read_bytes()))

def track(root,lane):
    dest=root/'clock'/lane
    dest.mkdir(exist_ok=True,parents=True)
    for f,r in frames(root,lane):
        out=dest/(f.stem+'.json')
        if out.exists():
            if json.loads(out.read_text())['field_sha']!=sha(f.read_bytes()):
                raise ValueError('bad field')
            continue
        st=time.monotonic()
        d=light(root,f)
        d.update(tail=float(r[10]),event=int(r[2]),dyad=list(map(float,r[11:])))
        if abs(d['Z']-float(r[4]))>1.e-7 or abs(d['t']-float(r[1]))>1.e-12:
            raise ValueError('bad moment or clock')
        save(out,d)
        print(lane,d['t'],d['C'],d['F'],round(time.monotonic()-st,2),flush=True)

if __name__=='__main__':
    root=Path(sys.argv[1]).resolve()
    for lane in sys.argv[2:]:
        track(root,lane)
