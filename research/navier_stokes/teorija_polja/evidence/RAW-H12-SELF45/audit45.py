"""Recompute transferred caps, pointwise signs and physical intervals from joined full-residual records."""
from assemble import *
from collections import defaultdict
import csv
def cap(y,theta,forcing):
    assert y>=0 and forcing>=0
    return up(y*sexp(theta)+forcing*(1+sexp(theta))/2)
def inspect_path(r,rows,origin=(0,0)):
    n=r['n'];dt=h/n;a,b=map(F,origin)
    projected=r['projected'];trace=r['trace'];nneg=0
    hi0=None;hi1=None
    for part,t in enumerate(trace):
        j=r['start']-1+part//n
        z=rows[j]
        assert z['j']==j+1
        q=velocity_gradient(lift(z['cell']),'phase')
        q['m']=min(q['m'],F(z['lap']['rate']))
        A,B,R,x,y=map(F,[t[k] for k in ('A','B','R','a','b')])
        assert A==max(x,a) and B==max(y,b)<R
        g=q['g'];lam=t['lam']
        if lam is None:assert x==cap(a,(g-nu)*dt,dt*q['r0'])
        else:
            L=F(lam)
            assert x==rt(cap(a*a,2*dt*(g+nu*L),2*dt*dict(q['dual'])[L]))
        cost=k45 if projected else lambda v:envelope(v)[0]
        alpha=q['linear']+cost(R)
        normcap=cap(b,dt*alpha,dt*(q['H']*A+q['r1']))
        squarecap=rt(cap(b*b,2*dt*alpha,2*dt*(q['m']*A*A+q['r1']*R)))
        assert min(normcap,squarecap)<R
        if t['method']=='tangent':
            if projected:
                d=t['delta'];assert d in (0,1)
                c=CP if d else CS
            else:
                d=3*t['tau']**2;c=C[t['tau']]
            l=F(t['L']);w=F(t['y'])
            mu=3*c*R/(4*w);rem=nu-mu
            assert l>=1 and w>0 and rem>=0
            al=q['linear']+c*R*w**3/4+mu*d-2*rem*l
            src=(q['m']+rem*l**2)*A**2+q['r1']*R
            assert y==rt(cap(b*b,2*dt*al,2*dt*src))<min(normcap,squarecap)
        else:
            assert t['method'] in ('norm','square') and y==min(normcap,squarecap)
        m1,m2,m3,m4=map(F,z['rates']['M'])
        v=F(z['rates']['zmax'][(part%n)*16//n])+F(z['rates']['dual'])
        v+=min(2*A*rt(m2),rt(m1)*B)*q['linear']+2*nu*min(A*rt(m4),B*rt(m3))
        v+=(q['linear']+max(0,cost(B)))*B**2
        assert F(t['hi'])==up(v)
        if part==nneg and v<0 and up(v)<0:
            nneg+=1
            if hi0 is None or up(v)>hi0:hi0=up(v)
        elif hi1 is None:hi1=up(v)
        a,b=x,y
    assert (r['start']-1)+F(nneg,n)==F(r['negative'])
    assert (r['start']-1)+F(len(trace),n)==F(r['through'])
    assert r['failed']==[r['start']+len(trace)//n,len(trace)%n+1]
    assert hi0==F(r['worst']['hi'])<0<=F(r['first']['hi'])==hi1
    for event in (r['first'],r['worst']):
        i=(event['cell']-r['start'])*n+event['index']-1
        assert up(sum(F(v) for v in event['terms'].values()))==F(event['hi'])==F(trace[i]['hi'])

def balance(rows,pieces):
    cells=[];tt=[];stats=[]
    for j,piece in enumerate(pieces):
        z=lift(rows[j]['cell'])
        info=dict(g=z['g'],H=z['H'],A=max(F(t['A']) for t in piece),a_end=F(piece[-1]['a']))
        cells.append(dict(z,dt=h,geometry=dict(gram=info)))
        tt.append(dict(end=F(piece[-1]['b']),peak=max(F(t['B']) for t in piece)))
        (d,jj,M),v=rows[j]['stats']
        stats.append(((F(d),F(jj),list(map(F,M))),tuple(map(F,v))))
    return physical(dict(case=case,cells=cells,routes=dict(combined=dict(trace=tt))),stats)
def parts_of(r):
    n=r['n'];tr=r['trace']
    return [tr[i*n:(i+1)*n] for i in range(len(tr)//n)]
def reduce_file(name,rows,base=None):
    raw=(ROOT45/(name+'.path')).read_bytes()
    r=json.loads(raw)
    if base:
        assert r['start']==44 and F(base['negative'])>=43
        t=base['trace'][43*16-1];start=t['a'],t['b']
        pre=parts_of(base)[:43]
    else:
        assert r['start']==1
        start=(0,0);pre=[]
    inspect_path(r,rows,start)
    if name=='late0':
        assert r['trace']==json.loads((ROOT43/'deep-lap.json.out').read_text())['trace']
    if name=='fine16':assert r['trace']==base['trace'][43*16:]
    ps=pre+parts_of(r)
    physical_path=balance(rows,ps)
    if name=='late0':assert norm(physical_path['rows'])==json.loads((ROOT43/'balance.json').read_text())['rows']
    joint=sum(w['P_integral'][0]>0 and w['Z'][1]<physical_path['Z0'] and w['rho'][1]<physical_path['rho0'] for w in physical_path['rows'])
    b={j:ps[j-1][-1]['b'] for j in (20,24,36,43,44,45,46,47) if j<=len(ps)}
    info={k:r[k] for k in ('n','start','negative','through','failed','worst','first')}
    info.update(negative_time=F(r['negative'])*h,through_time=F(r['through'])*h,sha256=sha(raw),parts=len(r['trace']),
                b=b,joint=joint,endpoint=physical_path['rows'][-1])
    print(name,float(F(r['negative'])),float(F(r['through'])),joint,flush=True)
    return r,info,physical_path
def audit(folder):
    data=inputs45(folder);prefix=json.loads((ROOT45/'prefix.out').read_text())
    assert len(prefix)==41
    for w,t in zip(data['late'],prefix):w.update(t)
    for rows in data.values():
        assert rows[0]['start']==digest(field)
        assert all(w['end']==v['start'] for w,v in zip(rows,rows[1:]))
        assert all(w['rates']['M']==w['stats'][0][2][1:] for w in rows)
    out={};boxes=defaultdict(list);base=None;all_physical={}
    for name in ('late0','early0','late1','early1','fine16','fine32','fine64','fine128'):
        key='late' if name.startswith('late') else 'early'
        r,info,phys=reduce_file(name,data[key],base if name.startswith('fine') else None)
        if name=='early1':base=r
        out[name]=info
        for j,w in enumerate(phys['rows'],1):
            assert w['time']==j*h
            for k in ('E','Z','rho','P_integral'):boxes[j,k].append(w[k])
        all_physical[name]=phys
    intervals={};multi=0
    for (j,k),vs in boxes.items():
        low=max(a for a,b in vs);high=min(b for a,b in vs)
        assert low<=high
        intervals.setdefault(j,{})[k]=[low,high]
        if len(vs)>1:multi+=1
    dns={}
    for grid in (80,96):
        file=ROOT45.parent/'RAW-H12-DISSIPATION40'/f'dns-{grid}-256.csv'
        with file.open() as f:sample=list(csv.DictReader(f))
        outside=[]
        for j,w in intervals.items():
            assert abs(F(sample[2*j]['t'])-h*j)<F(1,10**12)
            for k in ('E','Z','rho'):
                if not w[k][0]<=F(sample[2*j][k])<=w[k][1]:outside.append([j,k])
        dns[grid]=dict(tests=len(intervals)*3,outside=outside,
            reference={j:{k:sample[2*j][k] for k in ('E','Z','rho','P','nuJ','Zdot')} for j in (43,46,47) if j in intervals})
    B=F(json.loads((ROOT45/'late0.path').read_text())['trace'][687]['B'])
    b=F(json.loads((ROOT45/'late1.path').read_text())['trace'][687]['B'])
    compare=dict(B=B,old=envelope(B)[0]*B**2,same_input=k45(B)*B**2,propagated_B=b,propagated_cost=k45(b)*b**2)
    result=dict(CP=CP,accepted=sum(v['parts'] for v in out.values()),cases=out,common=multi,
                prefix_sha256=sha((ROOT45/'prefix.out').read_bytes()),dns=dns,self_at_43=compare)
    print(result['accepted'],multi,dns,flush=True)
    for file,obj in [('results',result),('intervals',intervals)]:
        (ROOT45/(file+'.json')).write_text(json.dumps(obj,default=str,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    audit(Path(sys.argv[1]) if len(sys.argv)>1 else None)
