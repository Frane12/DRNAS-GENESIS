"""Amplitude/shape split of main 35f00cc7 using exact derivatives of retained S."""
from measure import *
from geometry import fft

def split(path,n=None):
    t,N,a,x=field(path)
    K=a.shape[-1]-1
    n=n or N
    j=np.arange(-K,K+1)
    k=np.ix_(j,j,np.arange(K+1))
    q=sum(i*i for i in k)
    w=np.where(k[2]==0,1.,2.)
    energy=np.sum(abs(a)**2,axis=0)*w
    H=matrix([np.sum(energy*q*k[i]*k[l])*.5 for i,l in IJ])
    def real(b):
        temp=np.zeros((n,n,n//2+1),complex)
        temp[j[:,None]%n,j[None,:]%n,:K+1]=b
        return fft.irfftn(temp,s=(n,)*3,norm='forward',overwrite_x=True)
    grad=np.zeros((3,n,n,n))
    sq=np.zeros((n,n,n))
    for ix,(i,l) in enumerate(IJ):
        hat=.5j*(k[i]*a[l]+k[l]*a[i])
        value=real(hat)
        mult=1 if i==l else 2
        sq+=mult*value**2
        for direction in range(3):
            grad[direction]+=mult*value*real(1j*k[direction]*hat)
    grad/=np.where(sq>0,np.sqrt(sq),1.)
    grad=grad.reshape(3,-1)
    Ha=grad@grad.T/n**3
    shape=H-Ha
    return dict(t=t,pad=n,Ha=Ha,Hgeom=shape,chi_a=3*np.cbrt(max(np.linalg.det(Ha),0))/np.trace(H),
                shape_fraction=shape.trace()/np.trace(H),field_sha=sha(path.read_bytes()))

def add(root,lane,pad=None):
    dest=root/('shape' if not pad else 'shape'+str(pad))/lane
    dest.mkdir(exist_ok=True,parents=True)
    for f,r in frames(root,lane):
        if pad and not int(r[2]):continue
        output=dest/(f.stem+'.json')
        if not output.exists():
            st=time.monotonic()
            d=split(f,pad)
            save(output,d)
            print(lane,d['t'],d['chi_a'],round(time.monotonic()-st,2),flush=True)

if __name__=='__main__':
    root=Path(sys.argv[1]).resolve()
    for N in [96,64,128,144,160]:
        for step in (1,2):
            lane=f'N{N}x{step}'
            while not (root/'flow'/lane/'trace').exists() or 'COMPLETE' not in (root/'flow'/lane/'trace').read_text():
                time.sleep(10)
            add(root,lane)
            if lane=='N96x1':
                add(root,lane,125)
                add(root,lane,160)
