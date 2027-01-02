"""One-state full-pressure observation and material derivative along the native RK4 flow."""
from flow import parent,validated,HERE,reference,name,sha,original,compact,NU,Path,sys,subprocess,struct,json,LANES
from geometry import Grid,IJ,matrix,ptr,save
from scipy import fft
import numpy as np
import ctypes as ct
import time,os

def library(root):
    so=root/'receiver.so'
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fPIC','-shared',
                    str(HERE/'receiver.cpp'),'-o',str(so)],check=True)
    lib=ct.CDLL(str(so))
    for fn,sig in ((lib.sources,'lpppp'),(lib.contract,'lpppp'),(lib.pick,'iiipppp')):
        fn.argtypes=[dict(l=ct.c_long,i=ct.c_int,p=ct.c_void_p)[i] for i in sig]
        fn.restype=None
    return lib

def data(path):
    raw=path.read_bytes()
    if path.suffix=='.modes':
        h=sha(original(raw))
    else:
        h=sha(raw)
        raw=compact(raw)
    n,m,t=struct.unpack_from('=iid',raw)
    k=(n-1)//3
    a=np.frombuffer(raw[16:-24*m],complex).reshape(3,2*k+1,2*k+1,k+1)
    x=np.frombuffer(raw[-24*m:],float).reshape(m,3)
    if m!=7168 or not np.isfinite(a).all() or not np.isfinite(x).all():
        raise ValueError('input')
    return h,t,n,a,x

def dev(a):
    return a-np.eye(3)*np.trace(a,axis1=-2,axis2=-1)[...,None,None]/3

def parcels(s,w,p,d,vt):
    """Columns are Z, I, signed determinant density; next five rows are derivatives."""
    a=matrix(s).transpose(2,0,1)
    wt=w.T
    aa=a@a
    q=aa.trace(axis1=1,axis2=2)
    h=np.sqrt(q)
    V=dev(np.stack([-aa,-wt[:,:,None]*wt[:,None,:]/4,
                    *[matrix(y).transpose(2,0,1) for y in (p,d,vt)]]))
    z=np.einsum('nij,knij->kn',a,V)
    m=-np.sqrt(6)*np.einsum('nij,nij->n',a,aa)
    dm=-3*np.sqrt(6)*np.einsum('nij,knij->kn',aa,V)
    return np.concatenate([np.stack([q,q*h,m])[None],np.stack([2*z,3*h*z,dm],axis=1)])

def observe(lib,path,event,pad=None,order=8):
    h,t,n,a,x=data(path)
    g=Grid(a,pad)
    m=len(x)
    def pick(f,u=None,L=order):
        y=np.empty((2,m))
        lib.pick(L,len(f),m,ptr(x),None if u is None else ptr(u),ptr(f),ptr(y))
        return y
    # Native velocity used to advance the particles (same order-eight stencil).
    k=g.K
    j=np.arange(-k,k+1)%n
    def native(b):
        temp=np.zeros((n,n,n//2+1),complex)
        temp[j[:,None],j[None,:],:k+1]=b
        return fft.irfftn(temp,s=(n,)*3,norm='forward',overwrite_x=True)
    vel=np.stack([native(b) for b in a])
    u=np.stack([pick(f,L=8)[0] for f in vel],axis=1)
    spin=np.stack([native(b) for b in g.spin])
    # Exact retained convolution since n>3K. Material RHS below uses all pressure modes.
    ix=(j[:,None],j[None,:],slice(0,k+1))
    v=np.stack([fft.rfftn(b,norm='forward')[ix] for b in np.cross(vel,spin,axis=0)])
    del spin,vel
    ir=sum(ki*vi for ki,vi in zip(g.k,v))/np.maximum(g.q,1)
    R=v-np.stack([ki*ir for ki in g.k])-NU*g.q*a
    E=np.sum(abs(a)**2*g.w)/2
    H=g.grad_gram(np.sum(abs(a)**2,axis=0)*g.q/2)
    Hd=g.grad_gram(np.sum((a.conj()*R).real,axis=0)*g.q)
    P=H.trace()
    tail=np.sum(abs(a)**2*g.q**2*g.w*sum((abs(b)>.8*k).astype(int) for b in g.k).clip(max=1))/(2*P)
    if np.linalg.eigvalsh(H)[0]<=1e-12*P:raise ValueError('unresolved Gram')
    chi=3*np.cbrt(np.linalg.det(H))/P
    G=chi*(np.linalg.inv(H)/3-np.eye(3)/P)
    symbol=2*sum(G[i,j]*g.k[i]*g.k[j] for i in range(3) for j in range(3))
    s=np.empty((6,*g.sh))
    for j,b in enumerate(g.S):s[j]=g.real(b)
    ps,adv=np.stack([pick(f,u) for f in s],axis=1)
    w=np.stack([g.real(b) for b in g.spin])
    pw=np.stack([pick(f)[0] for f in w])
    q=np.empty(g.sh)
    forces=np.empty((5,6,*g.sh))
    lib.sources(g.size,ptr(s),ptr(w),ptr(q),ptr(forces))
    del w
    ph=fft.rfftn(q,norm='forward',overwrite_x=True)/g.qfull
    del q
    for j,(i,l) in enumerate(IJ):
        forces[2,j]=fft.irfftn(g.freq[i]*g.freq[l]*ph,s=g.sh,norm='forward',overwrite_x=True)
    del ph
    L=np.empty_like(s)
    for j,b in enumerate(g.sym(R)):
        forces[3,j]=g.real(-NU*g.q*g.S[j])
        forces[4,j]=g.real(b)
        L[j]=g.real(symbol*g.S[j])
    p,d,vt=[np.stack([pick(f)[0] for f in y]) for y in forces[2:]]
    local=parcels(ps,pw,p,d,vt+adv)
    out=np.zeros((6,4))
    lib.contract(g.size,ptr(s),ptr(forces),ptr(L),ptr(out))
    out/=g.size
    if abs(out[-1,3]-np.sum(G*Hd))>1.e-7 or abs(out[3,3])>1.e-7:
        raise ValueError('Gram duality')
    return dict(field_sha=h,t=t,n=n,event=event,E=E,H=H,Hd=Hd,tail=tail,pad=g.n,
                power=np.sum((a.conj()*R).real*g.w),order=order,moments=out),local

def files(root,base,lane):
    for r in reference(lane)['clock']:
        if lane.startswith('N160') and r['t']<.374:continue
        if lane=='N160x4':continue
        f=base/parent(lane)/name(r['t'])
        validated(base,lane,r['t'],f,r['field_sha'])
        yield f,r['event'],None if base.name=='fresh' else r['field_sha']
    path=root/'flow'/lane
    for line in (path/'trace').read_text().splitlines():
        if line.startswith('DYAD '):
            _,t,e,*_=line.split()
            if lane=='N160x4' and float(t)<.599:continue
            yield (path/name(float(t))).with_suffix('.modes'),int(e),None

def measure(root,base,lane,lib,check=False):
    folder=root/('extra' if check else 'nodes')/lane
    folder.mkdir(exist_ok=True,parents=True)
    for path,event,known in files(root,base,lane):
        if check and (not lane.endswith('x1') or (event not in (2,3) and
                path.stem not in ('state_t040000','state_t045000','state_t047500'))):continue
        out=folder/(path.stem+'.json')
        arr=out.with_suffix('.npy')
        if out.exists() and arr.exists():
            row=json.loads(out.read_bytes())
            if sha(arr.read_bytes())!=row['local_sha'] or row['field_sha']!=data(path)[0]:
                raise ValueError('detached cache')
            continue
        st=time.monotonic()
        pad={64:120,96:160,160:270}[int(lane[1:].split('x')[0])] if check else None
        row,raw=observe(lib,path,event,pad,12 if check else 8)
        if known and known!=row['field_sha']:raise ValueError('history')
        np.save(arr,raw,allow_pickle=False)
        row['local_sha']=sha(arr.read_bytes())
        save(out,row)
        print(lane,row['t'],row['pad'],round(time.monotonic()-st,2),flush=True)

if __name__=='__main__':
    root,base=map(lambda x:Path(x).resolve(),sys.argv[1:3])
    lib=library(root)
    for lane in LANES:
        f=root/'flow'/lane/'trace'
        while not f.exists() or 'COMPLETE' not in f.read_text() or list(f.parent.glob('state*.bin')):
            time.sleep(3)
        measure(root,base,lane,lib)
    for lane in LANES:measure(root,base,lane,lib,True)
