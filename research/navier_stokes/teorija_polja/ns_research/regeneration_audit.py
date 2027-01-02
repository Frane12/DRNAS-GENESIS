"""Read-only rederivation. No imports from the measurement or campaign code."""
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid
from fractions import Fraction
import hashlib,gzip,sys,json,zipfile,io

ROOT=Path(__file__).resolve().parents[4]
NS=Path(__file__).resolve().parent
LANES=[f'N{n}x{s}' for n in (64,96,160) for s in (1,2)]+['N160x4']

def require(x,msg):
    if not x:raise ValueError(msg)

def check(a,b,tol=3e-8):
    a,b=np.asarray(a),np.asarray(b)
    require(a.shape==b.shape and np.all(np.isfinite(a)) and np.all(abs(a-b)<=tol*(1+abs(b))),
            'balance or shape mismatch: '+str(a)[:80]+' vs '+str(b)[:80])

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def validate_node(row):
    d=row['derived']
    H=np.array(row['H'])
    spec=np.linalg.eigvalsh(H)
    require(min(spec)>0 and row['pad']>4*((row['n']-1)//3),'rank or pressure alias')
    x=3*np.prod(spec)**(1/3)/spec.sum()
    a=np.array(row['moments'])
    (Z,I,m,_)=a[0]
    eta=m/I
    e=max(eta,0)
    C=I**(2/3)/Z
    check([d[k] for k in ('t','E','Z','M','I','eta','C','F','chi','Q','tail')],
          [row['t'],row['E'],Z,.0002*Z,I,eta,C,x*e**2,x,C*x*e**2,row['tail']])
    check(row['power'],-.0002*Z)
    check(a[-1,0],4*m/(3*np.sqrt(6))-.0002*spec.sum())
    check(a[3,[0,3]],np.zeros(2))
    check(a[4,0],-.0002*spec.sum())
    # Jacobi by cofactors, independent of the forward inverse Gram contraction.
    Hd=np.array(row['Hd'])
    detp=sum(np.linalg.det(np.column_stack([Hd[:,k] if k==j else H[:,k]
                                  for k in range(3)])) for j in range(3))
    check(a[-1,3],x*(detp/(3*np.linalg.det(H))-Hd.trace()/H.trace()))
    rates=a[1:].copy()
    transport=np.array([0.,0.,0.,rates[-1,3]-sum(rates[:4,3])])
    cut=rates[-1]-sum(rates[:4])-transport
    z,i,p,ch=np.vstack([rates[:4],transport,cut]).T
    de=p/I-m*i/I**2
    dc=2*i/(3*I**(1/3)*Z)-C*z/Z
    check(d['de'],de)
    check(d['dc'],dc)
    check(d['ch'],ch)
    check(d['df'],e*e*ch+2*e*x*de)
    # Differentiate Q = chi m_+^2 / (Z I^(4/3)) directly.
    Q=x*max(m,0.)**2/(Z*I**(4/3))
    check(d['R'],Q*(ch/x-z/Z-4*i/(3*I))+2*x*max(m,0.)*p/(Z*I**(4/3)))
    require(abs(eta)<=1+1e-8 and row['event']==d['event'],'signed cone')
    local=row['local']
    check(local['B'],np.add(local['B_positive_at_040'],local['B_nonpositive_at_040']))
    for k,b in local.items():
        iz,mz=b[0][1:]
        t=np.array(b)[1:,1:]
        vi,vm=np.vstack([t[:4],[0,0],t[-1]-t[:4].sum(axis=0)]).T
        r=d['zones'][k]
        check([r['eta'],r['f'],r['shape']],[mz/I,iz/I,mz/iz])
        check(r['edot'],vm/I-i*mz/I**2)
        check(r['edot'],np.array(r['fdot'])*r['shape']+np.array(r['shape_dot'])*r['f'])
        check(r['numerator'],vm/I)
        check(r['normalizer'],-i*mz/I**2)
    check(de,np.array(d['rate_residual'])+sum(np.array(d['zones'][k]['edot']) for k in 'ABC'))
    check(eta,d['sample_residual']+sum(d['zones'][k]['eta'] for k in 'ABC'))

def exact_window(rows):
    """Treat the archived binary64 E,Q as exact rationals, only on the interpolant."""
    from bisect import bisect_right
    end=Fraction(rows[-1]['E'])
    u=[Fraction(r['E'])-end for r in reversed(rows)]
    q=[Fraction(r['derived']['Q']) for r in reversed(rows)]
    require(u[0]==0 and all(a<b for a,b in zip(u,u[1:])),'clock order')
    def at(x):
        j=bisect_right(u,x)
        if j==len(u):return q[-1]
        return q[j-1]+(x-u[j-1])*(q[j]-q[j-1])/(u[j]-u[j-1])
    A=u[-1]*q[-1]
    J=sum((b-a)*(x+y)/2 for a,b,x,y in zip(u,u[1:],q,q[1:]))
    last=A+sum((a+b)*max(0,x-y)/2 for a,b,x,y in zip(u,u[1:],q,q[1:]))
    upper=[]
    for den in (2,4,16):
        knots=sorted(set(u+[x/den for x in u]))
        pos=net=Fraction(0)
        for a,b in zip(knots,knots[1:]):
            x,y=at(a)-at(den*a),at(b)-at(den*b)
            net+=(b-a)*(x+y)/2
            if min(x,y)>=0:
                pos+=(b-a)*(x+y)/2
            elif max(x,y)>0:
                pos+=(b-a)*max(x,y)**2/(2*abs(x-y))
        require(A+net*den/(den-1)==J,'rational lag identity')
        bound=A+pos*den/(den-1)
        require(J<=bound<=last,'rational window order')
        last=bound
        upper.append(bound)
    return J,upper

def validate_lag(rows,v):
    value,upper_exact=exact_window(rows)
    check(v['J'],float(value),1.e-12)
    check([w['upper'] for w in v['horizons']],list(map(float,upper_exact)),1.e-12)
    # Independently integrate an affine primitive with explicit sign-root splitting.
    u=np.array([r['E']-rows[-1]['E'] for r in rows])[::-1]
    q=np.array([r['derived']['Q'] for r in rows])[::-1]
    require(min(np.diff(u))>0,'decreasing energy')
    J=trapezoid(q,u)
    check(J,v['J'],1e-12)
    start=u[-1]*q[-1]
    check(start,v['start'],1e-12)
    check(v['point'],start+np.dot(np.maximum(-np.diff(q),0.),(u[1:]+u[:-1])/2),1e-11)
    check(v['signed_work'][-1]+sum(v['signed_work'][:-1]),J-start,1e-11)
    check([w['delta'] for w in v['horizons']],[.5,.25,.0625])
    rates=np.array([r['derived']['R'] for r in rows])
    time=np.array([r['derived'].get('t',idx) for idx,r in enumerate(rows)])
    inc=(rates[:-1]+rates[1:])*np.diff(time)[:,None]/2
    residual=np.diff(q[::-1])-inc.sum(axis=1)
    path=np.vstack([np.zeros(7),np.cumsum(np.column_stack([inc,residual]),axis=0)])[::-1]
    weight=(u[:-1]+u[1:])/2
    check(v['signed_work'],weight@(-np.diff(path,axis=0)),1.e-11)
    check(v['correction_L1'],weight@abs(residual[::-1]),1.e-11)
    check(v['split'],start+weight@np.maximum(0,-np.diff(path,axis=0)).sum(axis=1),1.e-11)
    prev=v['point']
    for w in v['horizons']:
        delta=w['delta']
        knots=np.unique(np.r_[u,u*delta])
        diff=np.interp(knots,u,q)-np.interp(knots/delta,u,q)
        ix=np.where(diff[:-1]*diff[1:]<0)[0]
        zeros=knots[ix]-diff[ix]*np.diff(knots)[ix]/np.diff(diff)[ix]
        grid=np.sort(np.r_[knots,zeros])
        f=np.maximum(0.,np.interp(grid,knots,diff))
        upper=start+trapezoid(f,grid)/(1-delta)
        physical=path[:,:5].sum(axis=1)
        pressure=path[:,2]
        def work(values):
            y=np.interp(knots,u,values)-np.interp(knots/delta,u,values)
            i=np.flatnonzero(y[:-1]*y[1:]<0)
            roots=knots[i]-y[i]*np.diff(knots)[i]/np.diff(y)[i]
            g=np.sort(np.r_[knots,roots])
            return trapezoid(np.maximum(0.,np.interp(g,knots,y)),g)/(1-delta)
        other=work(physical-pressure)
        check([w[k] for k in ('physical','opposition','without_pressure','projection','error','channel_clip')],
              [start+work(physical),work(pressure)+other-work(physical),start+other,
               work(path[:,5]),work(path[:,6]),start+sum(work(v0) for v0 in path.T)],1e-11)
        check(w['upper'],upper,1e-11)
        check(w['signed'],J,1e-11)
        check(w['lower']+upper,J+start,1e-11)
        require(w['lower']<=J+1e-12 and J<=upper+1e-12 and upper<=prev+1e-12
                and upper<=w['channel_clip']+1e-12 and w['opposition']>=-1e-12,'window inequality')
        prev=upper

def validate_receivers(rows,z,report,cross,weight):
    turn=[r for r in rows if .4-1e-9<=r['t']<=.475+1e-9]
    b=np.array([z[r['local_sha']] for r in turn])
    require(b.shape==(len(turn),6,2,2048),'particle payload')
    t=np.array([r['t'] for r in turn])
    I=np.array([r['moments'][0][1] for r in turn])
    di=np.array([r['moments'][3][1] for r in turn])
    for r,a in zip(turn,b):
        check(a@weight,np.array(r['local']['B'])[:,1:])
    h,m=b[:,0,0],b[:,0,1]
    rho=m/h
    dp=b[:,3,1]-rho*b[:,3,0]
    for key,ids in {'B':np.ones_like(m[0],bool),'old':m[0]>0,'other':m[0]<=0,
                    **{a+c:((m[0]>0)==(a=='+'))&((m[-1]>0)==(c=='+'))
                       for a in '+-' for c in '+-'}}.items():
        r=report[key]
        w=weight*ids
        share=(m@w)/I
        check(r['share'],share[[0,-1]])
        require(r['count']==int(ids.sum()),'cohort count')
        p=(b[:,3,1]@w-share*di)/I
        check([r['pressure_first'],r['pressure_last']],p[[0,-1]])
        check(r['pressure_shape'],trapezoid((dp@w)/I,t))
        check(r['pressure_shape']+r['pressure_mix'],trapezoid(p,t))
        check(r['projected'],trapezoid((b[:,-1,1]@w-share*np.array([r0['moments'][-1][1] for r0 in turn]))/I,t))
    for key,mask in [('up',(m[:-1]<=0)&(m[1:]>0)),('down',(m[:-1]>0)&(m[1:]<=0))]:
        a=dp[1:][mask]
        c=dp[:-1][mask]
        info=cross[key]
        check([info['total'],info['ids'],info['both_positive'],info['both_negative'],info['undecided']],
              [len(a),mask.any(axis=0).sum(),(np.minimum(a,c)>0).sum(),(np.maximum(a,c)<0).sum(),(a*c<=0).sum()])

def verify(root):
    registry=json.loads((root/'registry.json').read_text())
    require(registry['schema']=='SIGNED_REGENERATION_1' and registry['regularity']=='OPEN'
            and registry['proof'] is False and registry['numerical']=='REFINE','claims')
    for f,h in registry['source'].items():require(sha(ROOT/f)==h,'source '+f)
    for f,h in registry['files'].items():require(sha(root/f)==h,'archive '+f)
    dy=NS.parent/'sustavi_4_0/systems_adversarial/dyadic_escape_energy_clock'
    raw=b''.join(f.read_bytes() for f in sorted(dy.glob('*.zip.part*')))
    require(hashlib.sha256(raw).hexdigest()==(dy/'SHA256_DYADIC').read_text().split()[0],'labels')
    labels=np.load(io.BytesIO(zipfile.ZipFile(io.BytesIO(raw)).read('nemesis_refine/labels.npz')))
    weight=labels['weights'][labels['labels']==1]
    total=0
    exact_count=0
    results={}
    for lane in LANES:
        d=json.loads(gzip.decompress((root/(lane+'.json.gz')).read_bytes()))
        rows=d['book']['nodes']
        st=np.array(d['steps'])
        t,h,prev,after,cost=st.T
        require(min(prev-after)>0 and min(cost)>0 and min(h)>0,'nonphysical update')
        check(t[:-1]+h[:-1],t[1:],1.e-12)
        check(prev[1:],after[:-1],1.e-10)
        check(after[-1],rows[-1]['E'])
        check(t[-1]+h[-1],rows[-1]['t'])
        check(d['gate']['peak_relative'],max(abs(after-prev+cost)/cost))
        require(d['gate']['status']==('REFINE' if d['gate']['peak_relative']>.01 else 'PASS'),'temporal gate')
        anchors={r['t']:r['field_sha'] for r in rows}
        for part,seq in d['book'].items():
            for r in seq:
                validate_node(r)
                if part=='extra':require(anchors[r['t']]==r['field_sha'],'different padding state')
                if r['event']:check(r['derived']['Z'],4.89255963064659*2**r['event'])
                total+=1
        check([r['event'] for r in rows if r['event']],([3] if lane=='N160x4' else
               [2,3] if lane.startswith('N160') else [1,2,3,4]))
        if lane=='N160x4':
            parent=json.loads(gzip.decompress((root/'N160x2.json.gz').read_bytes()))['book']['nodes']
        else:
            parent=rows
        second=next(r for r in parent if r['event']==2)
        check([t[0],prev[0]],[second['t'],second['E']],1.e-11)
        require(max(h)<=.005/int(lane[-1])+1.e-12,'step cap')
        if lane=='N160x4':continue
        ref=NS/'replays/0.45.0'/(lane+'.json.gz')
        known=json.loads(gzip.decompress(ref.read_bytes()))['rows']
        if registry['origin'].startswith('matched'):
            require(all(anchors.get(r['t'])==r['field_sha'] for r in known['clock']
                        if not lane.startswith('N160') or r['t']>.374),'detached trajectory')
        for r in known['full']:
            if r['t'] not in anchors:continue
            q=next(b['derived'] for b in rows if b['t']==r['t'])
            check([q['C'],q['eta'],q['chi'],sum(q['de']),sum(q['dc'])],
                  [r['C'],r['eta'],r['chi'],r['rates']['projected']['eta'],r['rates']['projected']['C']])
        for key,v in d['lag'].items():
            a,b=d['ledger'][key]['times']
            seq=[r for r in rows if a<=r['t']<=b]
            validate_lag(seq,v)
            exact_count+=1
        with np.load(root/(lane+'.npz'),allow_pickle=False) as z:
            validate_receivers(rows,z,d['adversaries']['400-475'],d['crossings'],weight)
            if lane.startswith('N96'):
                require(np.max(np.array(d['match']['errors'])[:,1:])<1e-10,'restart')
                seq=sorted(d['book']['dense']+[r for r in rows if .4-1e-9<=r['t']<=.5+1e-9],key=lambda r:r['t'])
                check([r['t'] for r in seq],np.linspace(.4,.5,20*int(lane[-1])+1))
                ts,hs,before,after,loss=np.array(d['substeps']).T
                check(ts,[r['t'] for r in seq[:-1]],1.e-11)
                check(ts+hs,[r['t'] for r in seq[1:]],1.e-11)
                check(before,[r['E'] for r in seq[:-1]],1.e-11)
                check(after,[r['E'] for r in seq[1:]],1.e-11)
                require(min(loss)>0 and min(before-after)>0,'dense energy')
                validate_receivers(seq,z,d['dense_trials']['400-475'],d['dense_crossings'],weight)
                exact_count+=1
                validate_lag([r for r in seq if r['t']<=.475+1e-9],d['dense_lag'])
        results[lane]=[float(np.diff(d['adversaries']['400-475'][k]['share'])[0]) for k in ('B','old','other')]
    return dict(status='PASS',scope='archived numerical and signed balances',nodes=total,
                exact_interpolant_windows=3*exact_count,change_B_old_other=results,regularity='OPEN',proof_global=False)

if __name__=='__main__':
    try:out=verify(Path(sys.argv[1]))
    except (ValueError,TypeError,KeyError,OSError,ArithmeticError,IndexError) as err:
        out=dict(status='FAIL',error=str(err),regularity='OPEN',proof_global=False)
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(out)
    sys.exit(out['status']!='PASS')
