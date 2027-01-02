"""Read-only replay of the small ledger. No import from the solver."""
import gzip
import json
import hashlib
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import eigh


def check(ok,what):
    if not ok:
        raise ValueError('FAIL '+what)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_node(r):
    x,v=r['raw'],r['view']
    errors=[]
    def match(a,b):
        err=np.linalg.norm(np.asarray(a)-b)/(1+np.linalg.norm(b))
        check(np.isfinite(err) and err<2e-7,'tensor or force mismatch')
        errors.append(err)
    g,b,h=[np.array(x[k]) for k in ('G','B','H')]
    match(b.sum(0),x['direct'])
    match(np.trace(h.sum(0)),x['Zdd'])
    match(np.sum(x['forces'],axis=0),np.stack([b,h]))
    match(np.trace(b,axis1=1,axis2=2),v['rate'])
    m=x['band']
    match(sum(np.asarray(m[k]) for k in ('self','mixed','outside_pair','viscous')),m['rate'])
    match(np.sum(m['local'],axis=0),g)
    match(np.sum(m['local'][0],axis=0),m['G'])
    match(np.sum(m['local'][1],axis=0),np.zeros((3,3)))
    for k,n in v['spectral'].items():
        match(np.trace(m[k]),n)
    if 'miller' in r:
        m=r['miller']
        check(m['snapshot']==x['snapshot'],'Miller clock')
        match(m['tailD'],v['tailD'])
        for name in ('all','moving'):
            a=m[name]
            if a['status']!='PASS':
                check(not v['resolved'],'missing Miller metric')
                continue
            C,B,U,dC,dB=[np.array(a[k]) for k in ('C','B','basis','dC','dB')]
            lam=eigh(C,B,eigvals_only=True)
            match(np.trace(B),2.)
            match(np.trace(dB,axis1=-1,axis2=-2),0.)
            match(np.trace(dC[1]),0.)
            match(a['dD'][1],0.)
            match(lam,a['values'])
            match(C@U,(B@U)*lam)
            match(U.T@B@U,np.eye(3))
            match(np.linalg.det(B)*lam[0],a['shape']**2)
            n=a['block']
            check(n==sum(lam-lam[0]<=1e-8*max(lam)),'Miller cluster')
            Y=np.zeros((4,3-n,n))
            for j in range(n):
                for i in range(n,3):
                    Y[:,i-n,j]=U[:,i]@(dC-lam[j]*dB)@U[:,j]/np.sqrt(lam[j]*(lam[i]-lam[j]))
            match(Y,a['drivers'])
            match(np.array([[y.T@z for z in Y] for y in Y]),a['gram'])
            match(sum(Y).T@sum(Y),a['R'])
    for i,axis in enumerate(v['axes']):
        if axis['rank']<3:
            check(axis['status']=='REFINE','rank loss')
            continue
        G,B,H=g[i],b[i],h[i]
        c={k:np.asarray(t)[i] for k,t in r['channels'].items()}
        gate=v['rotation_gate'][i]
        extra=c['projection']+c['mask']+c['quadrature']
        match(c['stretch']+c['visc']+extra,B)
        match(c['turn']+c['radial']+c['mask']+c['quadrature'],B)
        match(np.trace(c['turn']),0.)
        match(eigh(B-extra,G,eigvals_only=True),gate['without_residuals'])
        match(eigh(B-c['turn'],G,eigvals_only=True),gate['without_turn'])
        if gate['threshold'] is not None:
            check(gate['threshold']>0 and gate['without_turn'][-1]<0,'invalid threshold')
            root=B+(gate['threshold']-1)*c['turn']
            match(np.linalg.eigvalsh(root)[-1]/(1+np.linalg.norm(root)),0.)
        lam,U=eigh(B,G)
        top=lam>=lam[-1]-axis['cluster_tol']*max(abs(lam))
        V=np.asarray(axis['basis'])
        check(top.sum()==axis['block']==V.shape[1],'partial eigenspace')
        for name,part in c.items():
            match(V.T@part@V,gate['restricted'][name])
        match(lam,axis['rates'])
        match(lam[-1],axis['relative'])
        match(B@V,G@V*lam[top])
        match(V.T@G@V,np.eye(top.sum()))
        J=H-B@np.linalg.solve(G,B)
        match(J,axis['J'])
        match(max(0.,eigh(J,G,eigvals_only=True)[-1]),axis['capacity'])
        ob=axis['oblique']
        projectors=[np.asarray(z['projector']) for z in ob['blocks']]
        match(sum(projectors),np.eye(3))
        D=sum(p@B@p for p in projectors)
        match(D,ob['diagonal'])
        if ob['rho'] is not None:
            match(eigh(B-D,-D,eigvals_only=True)[-1],ob['rho'])
            match(np.linalg.eigvalsh(B-ob['rho']*(-D)-D)[-1],0.)
        match(np.linalg.eigvalsh(V.T@J@V),axis['slope_block'])
        match(V.T@H@V-np.asarray(axis['required']),V.T@J@V)
        rot=axis['motion']
        match(V@np.linalg.pinv(V),rot['projector'])
        # Independent reduced resolvent on the physical complement.
        W=U[:,~top]
        D=[]
        for a,c in np.array(x['forces'])[:,:,i]:
            X=W.T@(c@V-(a@V)*lam[top])
            angles=X/(lam[top][None,:]-lam[~top,None])
            D.append((np.eye(3)-rot['projector'])@W@angles@np.linalg.pinv(V))
        gram=np.array([[np.sum(y*z) for y in D] for z in D])
        match(gram,rot['gram'])
        match(np.linalg.norm(sum(D))**2,rot['speed2'])
        match(gram.sum()-gram.trace(),rot['cross'])
        a=axis['principal']
        val,X=eigh(G)
        mask=val>=val[-1]-axis['cluster_tol']*val[-1]
        match(X[:,mask]@X[:,mask].T,a['projector'])
        if mask.sum()==1:
            w=X[:,-1]
            bonus=2*sum((w@B@y)**2/(val[-1]-s) for s,y in zip(val[:-1],X.T[:-1]))
            match(bonus,a['rotation'][0][0])
            match((w@H@w+bonus-(w@B@w)**2/val[-1])/val[-1],a['log_acceleration'][0])
    return max(errors)


def primitive(path,n,record):
    # Independent P_self via physical stretching, without the rotational RHS.
    from scipy.fft import irfftn
    check(digest(path)==record['raw']['snapshot'],'detached field')
    with np.load(path) as a:
        u=a['u'][:3]
    K=(n-1)//3
    k1=np.r_[0:K+1,-K:0]
    k=np.array(np.meshgrid(k1,k1,np.arange(K+1),indexing='ij')).reshape(3,-1)
    q=np.sum(k*k,axis=0)
    density=np.where(k[2]==0,1.,2.)*q*np.sum(abs(u)**2,axis=0)
    cutoff=np.average(q,weights=density)
    check(abs(record['raw']['band']['center2']-cutoff)<1e-10,'Miller scale')
    selected=(q>=cutoff/4)&(q<4*cutoff)
    def derivative(v):
        a=np.zeros((n,n,n//2+1),complex)
        a[tuple(k)]=1j*v*selected
        return irfftn(a,s=(n,n,n),norm='forward')
    A=np.array([[derivative(v*d) for d in k] for v in u])
    w=np.stack([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
    work=np.einsum('ij...,j...->i...',A,w)
    total=work.reshape(3,-1)@w.reshape(3,-1).T/n**3
    error=np.max(abs((total+total.T)/2-record['raw']['band']['self']))
    check(error<1e-8,'P_self via physical stretching')
    return float(error)


def verify(root):
    book=json.loads((root/'registry.json').read_text())
    check(book['regularity']=='OPEN' and not book['proof'] and book['schema']=='JOJO_MILLER_1','scope')
    for f,sha in book['sources'].items():
        check(digest(Path(__file__).resolve().parents[4]/f)==sha,'changed source')
    check(set(book['groups'])=={'K5','phase0','phase4','phase9'},'missing group')
    count=0
    worst=0.
    direct=[]
    records={}
    for group,family in book['groups'].items():
        for name,lane in family['lanes'].items():
            f=root/(name+'.json.gz')
            check(digest(f)==book['files'][f.name],'changed observation')
            d=json.loads(gzip.decompress(f.read_bytes()))
            rows=d['rows']
            spec=d['book']['spec']
            check(len(rows)==len(d['book']['rows'])==(41 if name.endswith('half') else 21),'clock')
            check(spec['nu']==.0001 and ((name!='K5-80-half') or
                  (spec['dt']==.005 and spec['cfl']==.275)),'wrong control')
            last=None
            for i,(r,receipt) in enumerate(zip(rows,d['book']['rows'])):
                raw=r['raw']
                check(raw['snapshot']==receipt['sha256'] and r['view']['t']==raw['t']==receipt['t']
                      and raw['prev']==last and abs(raw['t']-.5*i/(len(rows)-1))<1e-12,'not same state')
                last=raw['band']['center2']
                check('miller' in r and r['miller']['code']==[book['sources'][
                    'runtime/core/integration/fluid3d/jojo_miller/'+k+'.py'] for k in ('miller','physics')],
                      'missing Miller observation')
                worst=max(worst,check_node(r))
                count+=1
            if name in ('K5-80','K5-112'):
                for j in (10,20):
                    path=Path(__file__).parent/'replays/0.43.0'/name/'checkpoints'/f'{j:03}.npz'
                    # Exact archive binding is mandatory for the published replay.
                    if path.exists() and rows[j]['raw']['snapshot']==digest(path):
                        direct.append(primitive(path,spec['N'],rows[j]))
            q=[r['view'] for r in rows]
            z=[v['spectral']['G'] for v in q]
            warning=next((v['t'] for v in q if
                max(v['tailD'],v['tail'],v['edge'])>book['tail_limit'] or v['cut']
                or not v['resolved'] or any(a['rank']<3 for a in v['axes'])),None)
            check(warning==lane['first_warning'] and book['tail_limit']==.01,'tail control')
            def qualify(i):
                s=q[i]['spectral']
                return s['rate']>0 and z[i]-max(s['boundary'],0)>max(z[:i])
            check(lane['records']==[i for i in range(1,len(q)) if qualify(i)],'false record')
            records[name]=[]
            for event in lane['events']:
                check(event['times']==[q[i]['t'] if i is not None else None for i in event['indices']],
                      'event clock')
                a,b=[book['axes'].index(event[k]) for k in ('source','receiver')]
                i,j,k,l=event['indices']
                rate=[v['axes'][a]['relative'] for v in q]
                check(i<j and rate[i-1]>0>=max(rate[i:j]) and rate[j]>0,'wrong reopening')
                if 'capacity' in event:
                    duration=np.diff([v['t'] for v in q[i:j+1]])
                    for key in ('capacity','slope'):
                        vals=[v['axes'][a]['capacity'] if key=='capacity' else
                              max(v['axes'][a]['slope_block']) for v in q[i:j+1]]
                        total=sum(dt*(u+w)/2 for dt,u,w in zip(duration,vals,vals[1:]))
                        check(np.isclose(total,event[key]),'reopening integral')
                if k is not None:
                    check(event['leader']==book['axes'][np.argmax(q[k]['rate'])] and
                          np.isclose(event['share'],q[k]['rate'][b]/sum(q[k]['rate'])),'receiver share')
                    check(a!=b and j<k and q[k-1]['rate'][b]<=0 and q[k]['rate'][b]>max(q[k]['rate'][a],0)
                          and sum(q[k]['rate'])>0,'wrong handover')
                if l is not None:
                    check(k is not None and k<l and qualify(l) and q[l]['rate'][b]>max(q[l]['rate'][a],0),
                          'incomplete witness')
                    records[name].append(event['times'])
            if family['status']=='PASS':
                check(any(e['status']=='PASS' and e['clean'] for e in family['candidates'])
                      and records[name],'unsupported pass')
    if root.name=='0.44.0':
        check(len(direct)==4,'missing archived control field')
    check(count==293,'incomplete panel')
    return dict(status='PASS',scope='stored tensor identities and ordered witnesses only',
                nodes=count,physical_self_errors=direct,relative_residual=worst,records=records,proof=False,regularity='OPEN')


if __name__=='__main__':
    try:
        result=verify(Path(sys.argv[1]))
    except (ValueError,KeyError,OSError,IndexError,TypeError,np.linalg.LinAlgError) as err:
        result=dict(status='FAIL',error=str(err),proof=False,regularity='OPEN')
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(result['status'],result.get('error',''))
    sys.exit(int(result['status']!='PASS'))
