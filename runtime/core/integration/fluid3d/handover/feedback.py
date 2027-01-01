"""Old and fresh signed pressure returns on all time nodes of both quadratures."""
from observe import np, fft, sha, save, read, avg, dot, need, norm, Path, json, Mesh, zones, sys, time
from pressure import padded, symbols
from balances import radial
from scipy.integrate import simpson


def evaluate(g,state):
    # The return source is K-limited. Transform the receiver omega_i omega_j
    # only once per pair. Periodic kernel contact stays in the near part.
    gp=padded(g)
    w=gp.real(g.curl(state[:3]))
    mu,_=zones(gp.real(state[3]))
    near=radial(gp)
    source=state[4:]
    values=np.zeros((2,3,2))
    exact=np.zeros((2,3))
    for i,j,t in symbols(gp):
        shape=fft.irfftn(t,s=gp.shape)
        short=fft.rfftn(shape*near)[gp.index]
        keep=t[gp.index]
        prod=-(1 if i==j else 2)*w[i]*w[j]
        for b in range(3):
            receiver=gp.hat(mu[b]*prod).conj()*gp.weight
            exact[:,b]+=(source@(keep*receiver)).real
            values[:,b,0]+=(source@(short*receiver)).real
    values[:,:,1]=exact-values[:,:,0]
    energy=(np.abs(source)**2)@g.weight
    return dict(matrix=values,norm=np.sqrt(energy),mean=source[:,0].real,
                tail=(np.abs(source)**2)@(g.weight*g.edge)/np.maximum(energy,1e-300))


def series(folder,dst):
    book=json.loads((folder/'run.json').read_text())
    spec=book['spec']
    g=Mesh([spec['N']]*3,spec['lens'])
    dst.mkdir(exist_ok=True,parents=True)
    for i,row in enumerate(book['rows']):
        path=folder/row['path']
        need(sha(path)==row['sha256'],'changed snapshot')
        out=dst/f'{i:03}.json.gz'
        if out.exists():
            need(read(out)['snapshot']==row['sha256'] and read(out)['code']==sha(Path(__file__)),
                 'changed memory receipt')
            continue
        with np.load(path) as d:
            data=evaluate(g,d['u'])
            data['source_mean']=d['source'][0].real
        save(out,dict(t=row['t'],snapshot=row['sha256'],code=sha(Path(__file__)),**data))
        print(folder.name,'feedback',i,flush=True)


def audit(rows):
    t=np.array([v['t'] for v in rows])
    j=len(t)//2
    dt=np.diff(t)
    need(abs(t[j]-.25)<1e-12 and abs(t[-1]-.5)<1e-12 and np.all(dt>0),'wrong time split')
    f=np.array([v['source_mean'] for v in rows])
    m=np.array([v['mean'] for v in rows])
    predicted=np.zeros_like(m)
    for i,h in enumerate(dt,1):
        predicted[i]=predicted[i-1]
        predicted[i,int(i>j)]+=h*(f[i]+f[i-1])/2
    need(norm(predicted-m)<1.e-10 and norm(m[:j+1,1])==0,'cohort injection or reset')
    rms=np.array([v['norm'] for v in rows])
    need(np.max(np.diff(rms[j:,0]))<1e-8,'old record gained without injection')
    signal=np.array([v['matrix'] for v in rows])[j:]
    weight=(.5-t[j:])[:,None,None,None]
    return dict(closure=norm(predicted-m),peak_tail=np.max([v['tail'] for v in rows],axis=0),
                at_split=rms[j],at_end=rms[-1],unweighted=simpson(signal,x=t[j:],axis=0),
                weighted=simpson(weight*signal,x=t[j:],axis=0),
                trapezoid=np.trapezoid(weight*signal,t[j:],axis=0),
                core_total=simpson(weight*signal,x=t[j:],axis=0)[:,0,:].sum())


if __name__=='__main__':
    root=Path(sys.argv[1])
    for name in sys.argv[2:]:
        series(root/name,root/'results'/name/'feedback')
