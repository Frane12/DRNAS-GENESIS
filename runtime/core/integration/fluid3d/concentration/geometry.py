"""Instantaneous signed concentration jets. No inferred terminal energy."""
from evolve import HERE,NU,np,json,sha,Path,subprocess
import ctypes as ct
from scipy import fft
from scipy.ndimage import map_coordinates
from itertools import combinations
import os,time
IJ=((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))
NAMES=['strain','rotation','pressure','viscosity','transport','projected']

def matrix(v):
    x,y,z,a,b,c=v
    return np.array([[x,a,b],[a,y,c],[b,c,z]])

def kernel(root):
    p=root/('moments-'+sha((HERE/'moments.cpp').read_bytes())+'.so')
    if not p.exists():
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
                        '-fPIC','-shared',str(HERE/'moments.cpp'),'-o',str(p)],check=True)
    lib=ct.CDLL(str(p))
    for f,types in [(lib.moments,'lppip'),(lib.gradient,'lpppppp'),(lib.sources,'lpppp')]:
        f.argtypes=[dict(l=ct.c_long,p=ct.c_void_p,i=ct.c_int)[t] for t in types]
        f.restype=None
    return lib

def ptr(x):
    if not x.flags.c_contiguous or x.dtype!=np.float64:
        raise ValueError('bad buffer')
    return x.ctypes.data

def field(path):
    with open(path,'rb') as f:
        n,count=np.fromfile(f,np.int32,2).astype(int)
        t=np.fromfile(f,float,1)[0]
        u=np.fromfile(f,complex,3*n*n*(n//2+1)).reshape(3,n,n,-1)
        x=np.fromfile(f,float).reshape(count,3)
    K=(n-1)//3
    k=np.arange(-K,K+1)
    return t,n,u[:,k[:,None]%n,k[None,:]%n,:K+1].copy(),x

class Grid:
    def __init__(self,a,N=None):
        self.K=K=a.shape[-1]-1
        self.n=n=N or fft.next_fast_len(4*K+1,real=True)
        if n<=4*K:
            raise ValueError('pressure product requires >4K')
        self.size=n**3
        self.sh=(n,)*3
        self.box=(n,n,n//2+1)
        k=np.arange(-K,K+1)
        self.ix=(k[:,None]%n,k[None,:]%n,slice(0,K+1))
        self.k=x,y,z=np.ix_(k,k,np.arange(K+1))
        self.q=x*x+y*y+z*z
        self.w=np.where(z>0,2.,1.)
        self.a=a
        self.spin=np.stack([1j*(self.k[i]*a[j]-self.k[j]*a[i]) for i,j in [(1,2),(2,0),(0,1)]])
        self.S=self.sym(a)
        u=np.rint(fft.fftfreq(n)*n)
        self.freq=np.ix_(u,u,np.arange(n//2+1))
        self.qfull=sum(v*v for v in self.freq)
        self.qfull[0,0,0]=1.
    def sym(self,a):
        return np.stack([.5j*(self.k[i]*a[j]+self.k[j]*a[i]) for i,j in IJ])
    def real(self,b):
        buff=np.zeros(self.box,complex)
        buff[self.ix]=b
        return fft.irfftn(buff,s=self.sh,norm='forward',overwrite_x=True)
    def hat(self,b):
        return fft.rfftn(b,norm='forward')[self.ix]
    def grad_gram(self,z):
        return matrix([np.sum(z*self.k[i]*self.k[j]*self.w) for i,j in IJ])
    def tensors(self):
        def gram(a,weight):
            a=a.reshape(3,-1)
            return ((a*weight.ravel())@a.conj().T).real
        e=np.sum(abs(self.a)**2,axis=0)
        A=self.grad_gram(e)
        B=gram(self.a,self.w*self.q)
        W=gram(self.spin,np.broadcast_to(self.w,self.q.shape))
        L=gram(self.a,np.broadcast_to(self.w,self.q.shape))/2
        H=self.grad_gram(e*self.q/2)
        Ai=np.array([self.grad_gram(abs(x)**2) for x in self.a])
        return dict(H=H,A=A,B=B,W=W,kinetic=L,E=np.trace(L),Zspec=A.trace()/2,
                    Ai=Ai,m=3*np.cbrt(max(0.,np.linalg.det(A))),
                    mc=3*np.cbrt(np.maximum(0.,np.linalg.det(Ai))).sum())

def ratios(base,der,H,Hd):
    Z,I,T,L,_,*v=base
    P=H.trace()
    C=I**(2/3)/Z
    K=matrix(v)/(Z*I**(1/3))
    C2=L**(2/3)/Z
    eta=-3*np.sqrt(6)*T/I
    chi=3*np.cbrt(max(np.linalg.det(H),0.))/P if P>0 else 0.
    F=chi*max(eta,0)**2
    reg=np.linalg.eigvalsh(H)[0]>1.e-12*P
    row=dict(Z=Z,M=2*NU*Z,C=C,C2=C2,K=K,I=I,T=T,P=P,eta=eta,chi=chi,F=F,
             tied=int(round(base[4])),regular=bool(reg))
    changes={}
    for name,q,R in zip(NAMES,der,Hd):
        dz,di,dt,dl,_,*dv=q
        logc=2*di/(3*I)-dz/Z
        et=-3*np.sqrt(6)*dt/I-eta*di/I
        ch=chi*(np.trace(np.linalg.solve(H,R))/3-R.trace()/P) if reg else None
        changes[name]=dict(Z=dz,I=di,T=dt,H=R,logC=logc,C=C*logc,
            C2=None if row['tied'] else (C2*(2*dl/(3*L)-dz/Z) if L>0 else 0.),
            K=matrix(dv)/(Z*I**(1/3))-K*(dz/Z+di/(3*I)),
            eta=et,chi=ch,F=ch*max(eta,0)**2+2*chi*max(eta,0)*et if reg else None)
    return dict(**row,rates=changes)

def material(g,x,labels,s):
    # Same IDs in every channel. Local cross terms vanish only after exact integration.
    W=np.stack([labels['weights']*(labels['labels']==i) for i in range(3)])
    coords=x.T*g.n/(2*np.pi)
    def sample(b):
        return map_coordinates(b,coords,mode='grid-wrap',order=3,prefilter=True)
    S=matrix([sample(v) for v in s]).transpose(2,0,1)
    norm=np.sqrt(np.sum(S*S,axis=(1,2)))
    bands=[]
    for mask in (g.q<25,(g.q>=25)&(g.q<64),(g.q>=64)&(g.q<225)):
        bands.append(matrix([sample(g.real(z*mask)) for z in g.S]).transpose(2,0,1))
    bands.append(S-sum(bands))
    pair=np.einsum('an,bnij,cnjk->abcik',W,np.array(bands),np.array(bands),optimize=True)
    return dict(Z=W@norm**2,I=W@norm**3,T=W@np.linalg.det(S),
                Knum=np.einsum('an,nij,njk->aik',W*norm,S,S,optimize=True),pair=pair)

def observe(g,lib,x=None,labels=None):
    info=g.tensors()
    n=g.size
    s=np.empty((6,*g.sh))
    for i,b in enumerate(g.S):
        s[i]=g.real(b)
    if x is not None:
        info['zones']=material(g,x,labels,s)
    w=np.stack([g.real(b) for b in g.spin])
    forces=np.empty((6,6,*g.sh))
    q=np.empty(g.sh)
    lib.sources(n,ptr(s),ptr(w),ptr(q),ptr(forces))
    del w
    ph=fft.rfftn(q,norm='forward')/g.qfull
    del q
    for b,(i,j) in enumerate(IJ):
        forces[2,b]=fft.irfftn(g.freq[i]*g.freq[j]*ph,s=g.sh,norm='forward',overwrite_x=True)
        forces[3,b]=g.real(-NU*g.q*g.S[b])
    del ph
    forces[4].fill(0)
    loss=np.zeros(g.sh)
    diff=np.zeros(g.sh)
    ds=np.empty_like(s)
    for k,a in zip(g.k,g.a):
        for j,b in enumerate(g.S):
            ds[j]=g.real(1j*k*b)
        velocity=g.real(a)
        lib.gradient(n,ptr(s),ptr(ds),ptr(velocity),ptr(forces[4]),ptr(loss),ptr(diff))
    del ds
    # Retain exactly the represented frequencies of the full Eulerian field.
    # No nonlinear force is omitted from the continuous pressure solve.
    hd=[]
    total=np.zeros_like(g.S)
    for term in forces[:5]:
        z=np.zeros_like(g.q,dtype=float)
        for j,b in enumerate(term):
            bh=g.hat(b)
            total[j]+=bh
            z+=(2 if j<3 else 4)*(bh*g.S[j].conj()).real
        hd.append(g.grad_gram(z))
    for j,b in enumerate(total):
        forces[5,j]=g.real(b)
    hd.append(sum(hd))
    buf=np.zeros((7,11))
    lib.moments(n,ptr(s),ptr(forces),6,ptr(buf))
    del forces
    base=buf[0]/n
    result=ratios(base,buf[1:]/n,info['H'],hd)
    z,I=result['Z'],result['I']
    h=np.sqrt(np.einsum('i...,i...->...',s,s)+np.einsum('i...,i...->...',s[3:],s[3:]))
    cov=[result['rates'][key]['logC'] for key in NAMES[:3]]
    cov.extend([-2*NU*((h*loss).mean()/I-loss.mean()/z),-NU*diff.mean()/I])
    return dict(**info,**result,cov=cov,full=sum(cov),pad=g.n,grad_error=loss.mean()-info['H'].trace())

def literal(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    raise TypeError(type(x))

def save(path,data):
    tmp=path.with_suffix('.partial')
    tmp.write_text(json.dumps(data,default=literal,allow_nan=False,separators=(',',':'))+'\n')
    tmp.replace(path)

def evaluate(root,path,pad=None):
    start=time.monotonic()
    t,n,a,x=field(path)
    g=Grid(a,pad)
    info=observe(g,kernel(root),x,np.load(root/'flow/labels.npz'))
    info.update(t=t,N=n,field_sha=sha(path.read_bytes()))
    print(path.parent.name,t,g.n,info['C'],info['full'],info['rates']['projected']['logC'],
          round(time.monotonic()-start,2),flush=True)
    return info
