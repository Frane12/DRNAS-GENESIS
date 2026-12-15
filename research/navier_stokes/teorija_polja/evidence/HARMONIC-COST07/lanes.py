"""Three independent readers of one set of retained Fourier coefficients."""
from pathlib import Path
import hashlib, json, sys
import numpy as np
from flow import Grid, inv, ft, dot

def grad(g,u):
    return inv(1j*u[:,None]*g.k[None,:])
def matvec(A,w):
    return np.einsum('ij...,j...->i...',A,w)
def curl_A(A):
    return np.array([A[2,1]-A[1,2], A[0,2]-A[2,0], A[1,0]-A[0,1]])
def dproduction(g,u,w,Aw,v):
    # At the current state both A w and A^T w equal S w.
    H=grad(g,v)
    return np.mean(2*dot(curl_A(H),Aw)+dot(w,matvec(H,w)))

def geometry(g,u):
    A=grad(g,u)
    w=curl_A(A)
    Aw=matvec(A,w)
    j=dot(Aw,w)
    return dict(P=j.mean(), pos=np.maximum(j,0).mean(), neg=np.maximum(-j,0).mean(),
                stretch2=dot(Aw,Aw).mean(), V=dproduction(g,u,w,Aw,-g.nu*g.k2*u))

def pressure(g,u):
    A=grad(g,u)
    w=curl_A(A)
    # Delta p = -trace(A^2). No Galerkin cutoff applied to pressure.
    source=ft(np.einsum('ij...,ji...->...',A,A))
    p=source/np.maximum(g.k2,1.)
    p[0,0,0]=0
    bp=0.
    for i in range(3):
        for j in range(i+1):
            bp+=(1 if i==j else 2)*np.mean(w[i]*w[j]*inv(g.k[i]*g.k[j]*p))
    return dict(Bp=bp,source_mean=abs(source[0,0,0]))

def dissipation(g,u):
    rhs=g.rhs(u)
    A=grad(g,u)
    w=curl_A(A)
    v=g.k2*u
    hi=(np.max(abs(g.k),axis=0)>=.8*g.M)
    X=g.inner(v,v)
    return dict(E=g.inner(u,u)/2,Y=g.inner(u,v),X=X,Et=g.inner(u,rhs),
                F=g.inner(v,rhs),Xt=2*g.inner(v,g.k2*rhs),
                Pt=dproduction(g,u,w,matvec(A,w),rhs),
                tail_X=g.inner(v,v*hi)/X if X else 0.)

def lane(path,mode):
    meta=json.loads((path/'meta.json').read_text())
    src=path/'states.npy'
    with src.open('rb') as f:
        digest=hashlib.file_digest(f,'sha256').hexdigest()
    assert digest==meta['hash']
    data=np.load(src,mmap_mode='r',allow_pickle=False)
    M=meta['M']
    # N>4M for exact periodic quartic averages (up to roundoff).
    N=meta['N'] if mode=='dissipation' else 4*(M+1)
    g=Grid(N,M,meta['nu'])
    fn={'geometry':geometry,'pressure':pressure,'dissipation':dissipation}[mode]
    records=[fn(g,g.lift(v)) for v in data]
    (path/(mode+'.json')).write_text(json.dumps(
        dict(hash=digest,grid=N,records=records),allow_nan=False))
    print(path.name,mode,len(data),flush=True)

if __name__=="__main__":
    lane(Path(sys.argv[1]),sys.argv[2])
