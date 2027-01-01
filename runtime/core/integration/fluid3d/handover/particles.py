"""Lagrangian lag tests. Particle IDs and initial weights are fixed across all controls."""
from observe import (np, fft, read, save, Path, json, Mesh, dot, mv, safe, zones, sha, need, sys)
from pressure import symbols, padded
from balances import curl_field


def gather(g,x,m):
    points=x/g.period*np.array(g.shape)
    base=np.floor(points).astype(int)-m//2+1
    weights=np.ones((m,*points.shape))
    for j in range(m):
        for i in range(m):
            if i!=j:
                weights[j]*=(points-base-i)/(j-i)
    indices=(base+np.arange(m)[:,None,None])%np.array(g.shape)
    sel=np.array(np.meshgrid(*([np.arange(m)]*3),indexing='ij')).reshape(3,-1)
    idx=tuple(indices[s,:,i] for i,s in enumerate(sel))
    W=weights[sel[0],:,0]*weights[sel[1],:,1]*weights[sel[2],:,2]
    def interpolate(field):
        return np.einsum('ij,ij->j',field[idx],W)
    return interpolate


def sample(g,state,x,full):
    gp=padded(g) if full else g
    interp=gather(gp,x,6)
    A=gp.gradient(state[:3])
    M=np.array([[interp(v) for v in row] for row in A])
    w=curl_field(M)
    s=mv(M,w)
    m=dot(w,w)
    p=dot(s,w)
    b=s-w*safe(p,m)
    out=dict(x=x,w=w,A=M,P=p,tilt_capacity=dot(b,b),m=m)
    if full:
        q=fft.rfftn(np.einsum('ij...,ji...->...',A,A))
        H=np.empty_like(M)
        for i,j,t in symbols(gp):
            H[i,j]=H[j,i]=interp(fft.irfftn(q*t,s=gp.shape))
        Hw=mv(H,w)
        out.update(H=H,brake=-dot(w,Hw),tilt=-2*dot(b,Hw))
    return out


def series(folder,dst):
    book=json.loads((folder/'run.json').read_text())
    spec=book['spec']
    g=Mesh([spec['N']]*3,spec['lens'])
    scale=round(.025/spec['sample'])
    dst.mkdir(exist_ok=True,parents=True)
    for i in (0,10,14,20):
        path=dst/f'{i:03}.npz'
        r=book['rows'][i*scale]
        src=folder/r['path']
        need(sha(src)==r['sha256'],'changed snapshot')
        if path.exists():
            with np.load(path) as old:
                need(str(old['source'])==sha(Path(__file__)) and str(old['snapshot'])==r['sha256'],
                     'changed particle sample')
            continue
        with np.load(src) as d:
            obs=sample(g,d['u'],d['x'],i in (10,14))
        with path.with_suffix('.tmp').open('wb') as f:
            np.savez_compressed(f,source=sha(Path(__file__)),snapshot=r['sha256'],**obs)
        path.with_suffix('.tmp').replace(path)
        print(folder.name,'particle observation',i,flush=True)


def lag(root,names):
    # Include particles in the near zone at birth, and keep the same IDs for
    # positive and adverse outcomes through all spatial and temporal controls.
    out={}
    for i,j in [(10,14),(14,20)]:
        tables={}
        for name in names:
            folder=root/name/'particles'
            pos=np.load(folder/'000.npz')['x']
            mu=zones(np.prod(np.cos((pos-pos[0])/2)**8,axis=1))[0]
            with np.load(folder/f'{i:03}.npz') as a, np.load(folder/f'{j:03}.npz') as b:
                tables[name]=np.stack([mu[1],a['brake'],a['tilt'],a['P'],b['P'],
                                       b['tilt_capacity']-a['tilt_capacity']])
        rows=np.stack(list(tables.values()))
        lo=rows.min(0)
        hi=rows.max(0)
        dp=rows[:,4]-rows[:,3]
        strict=lambda values:values.min(0)>np.ptp(values,axis=0)
        active=(lo[0]>.5)&strict(-rows[:,1])&strict(rows[:,2])
        positive=active&strict(dp)&strict(rows[:,4])&strict(-rows[:,3])
        negative=active&strict(-dp)
        cohorts={}
        for category,mask in [('brake_and_turn',active),('sign_reversal',positive),
                              ('further_decline',negative)]:
            indices=np.flatnonzero(mask)
            example=int(indices[0]) if indices.size else None
            cohorts[category]=dict(ids=indices,example=example,
                sample={name:v[:,example] for name,v in tables.items()} if indices.size else {})
        out[str(i)]=cohorts
    return out


if __name__=='__main__':
    root=Path(sys.argv[1])
    for name in sys.argv[2:]:
        series(root/name,root/'results'/name/'particles')
