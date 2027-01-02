"""Frozen-mask derivatives of the Miller pencil on the very same Fourier state."""
from physics import Mesh, Stage, Path, sha, np, need, read, save, json, dot
from scipy.linalg import eigh


def minimum(C,B,dC,dB,tol=1e-8):
    if any(np.linalg.eigvalsh(a)[0]<=tol*np.linalg.norm(a) for a in (C,B)):
        return dict(status='REFINE',reason='singular pencil')
    lam,U=eigh(C,B)
    top=lam-lam[0]<=tol*max(lam)
    V,W=U[:,top],U[:,~top]
    F=dC@V-(dB@V)*lam[top]
    inner=V.T@F
    gap=lam[~top,None]-lam[top]
    c=W.T@F
    # Retain a PSD matrix on the whole active block. For a multiple minimum,
    # no scalar branch or rotation internal to that block is identifiable.
    Y=c/np.sqrt(lam[top]*gap) if gap.size else c
    gram=np.einsum('aij,bik->abjk',Y,Y)
    full=Y.sum(0)
    return dict(status='PASS',values=lam,basis=U,block=int(top.sum()),
                shape=np.sqrt(np.linalg.det(B)*lam[0]),slope=np.linalg.eigvalsh(inner.sum(0)),
                drivers=Y,gram=gram,R=full.T@full)


def geometry(g,s,cut):
    adv=s.adv
    p=-1j*g.k*s.pressure
    F=np.array([adv,p,-s.nu*g.q*s.a,s.N-adv-p])
    # Compute M and its derivative before imposing solenoidality on the sum.
    # A separate pressure driver is longitudinal.
    def gramian(a):
        return a[:,None,:]*g.k[None,:,:]+g.k[:,None,:]*a[None,:,:]
    V=gramian(s.a)
    weights=g.weight*np.array([np.sqrt(g.invq),g.q])
    masks=np.stack([g.q>0,(g.q>=cut/4)&(g.q<4*cut)])
    weights=(masks[:,None]*weights).reshape(4,-1)
    def inner(A):
        z=np.einsum('ijk,ilk->jlk',V.conj(),A).real@weights.T
        return np.moveaxis(z,-1,0).reshape(2,2,3,3)
    M=inner(V)
    delta=np.array([inner(gramian(a)) for a in F])
    delta+=delta.swapaxes(-1,-2)
    result={}
    for i,name in enumerate(('all','moving')):
        C,L=M[i]
        D=np.trace(L)/4
        if D<=0:
            result[name]=dict(status='REFINE',reason='empty band')
            continue
        B=L/(2*D)
        dC,dL=delta[:,i,0],delta[:,i,1]
        dD=np.trace(dL,axis1=-1,axis2=-2)/4
        dB=(dL/2-dD[:,None,None]*B)/D
        result[name]=dict(D=D,C=C,B=B,dC=dC,dB=dB,dD=dD,**minimum(C,B,dC,dB))
    result['tailD']=np.sum(g.weight*g.q**2*dot(s.a,s.a.conj()).real*g.edge)/(2*result['all']['D'])
    return result


def cache(folder,base,book):
    dest=base/'geometry'
    dest.mkdir(exist_ok=True,parents=True)
    opt=book['spec']
    g=Mesh((opt['N'],)*3,opt['lens'])
    version=[sha(Path(__file__)),sha(Path(__file__).with_name('physics.py'))]
    rows=[]
    for i,r in enumerate(book['rows']):
        path=dest/f'{i:03}.json.gz'
        if path.exists():
            row=read(path)
        else:
            field=folder/r['path']
            need(sha(field)==r['sha256'],'different state')
            x=read(base/'nodes'/path.name)
            with np.load(field) as f:
                stage=Stage(g,f['u'][:3],opt['nu'])
            row=dict(snapshot=r['sha256'],code=version,**geometry(g,stage,x['band']['center2']))
            save(path,row)
        need(row['snapshot']==r['sha256'] and row['code']==version,'stale geometry')
        rows.append(row)
    return rows
