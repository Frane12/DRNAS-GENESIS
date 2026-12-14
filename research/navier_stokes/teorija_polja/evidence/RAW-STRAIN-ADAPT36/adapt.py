"""Post-selection on H05 and H12. Fixed clock, initial donors and dual limit."""
from gram import HERE,directional,prev,F,up,rt,q2
from barrier import trial,barrier
from focus import BASE,PARENT,controls,threshold,advance,radii,CG
from audit import localcontext,D,dec,transfer
import json,hashlib,sys

def inputs(key):
    for path,digest in ((PARENT/'protocol.json','d8dbfe88a4306b2124e9357df35dd56b33fced8a5ca5d8b440a53af6b0dec324'),
                        (PARENT/'check33.py','075ca3bf097f2e51df5cf0d5f7bc1a4df17dd7ec5e180a608a3bbfc58d6917fb'),
                        (BASE/'focus.py','e5c7d25f453e69f07dc2fe966a95b1ea84521a56520cc3056f0cd05f3d9c2d5a'),
                        (BASE/'audit.py','550f44dc36bd2609283536a7fb349d87b96e50c048ef434cdb618ec47db68e1b')):
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
    code,count=key.split('-')
    case=json.loads((PARENT/'protocol.json').read_text())['cases'][int(code[1:])-1]
    field=prev.initial_general(case)
    support=set(map(tuple,json.loads((HERE/'modes.json').read_text())[key]))
    assert len(support)==int(count) and case['id']==code and set(field)<=support
    assert all(prev.neg(q) in support and q2(q)>0 for q in support)
    return case,field,support

def make_row(pol,fa,support,case):
    K=case['K']; nu=F(case['nu']); dt=1/(128*nu*K*K)
    va=prev.refbox(pol)
    g=up(sum(rt(q2(q))*x/2 for q,x in va.items()))
    H=up(sum(q2(q)*x for q,x in va.items()))
    amps=[];act=[]
    for soft in (False,True):
        BU=rt(sum(prev.weight(q,K,soft)[0]*x*x for q,x in va.items()))
        VU=rt(sum(abs(prev.weight(q,K,soft)[1])*x*x for q,x in va.items()))
        amps.append((BU,VU));act.append(up(prev.signed_action(pol,K,nu,dt,soft)))
    return dict(dt=dt,r0=rt(sum(x*x for x in fa.values())),
                r1=rt(sum(q2(q)*x*x for q,x in fa.items())),
                outside2=sum(q2(q)*x*x for q,x in fa.items() if q not in support),
                g=g,H=H,amps=amps,n=len(fa)),act

def reference(case,field,support):
    nu=F(case['nu']);dt=1/(128*nu*case['K']**2)
    start=field
    for j in range(128):
        pol,raw,end=prev.polynomial(start,support,dt,nu)
        assert pol[0]==start
        fa=prev.resbox(pol,raw,dt,nu)
        z,act=make_row(pol,fa,support,case)
        yield z,act,directional(pol,z['g'],z['H'])
        start=end

routes=('original','pair','gram','square','combined')
def track(case,field,support,rows):
    K=case['K'];nu=F(case['nu']);old=prev.donors(field,K)
    prefix=case['id']=='H12' and len(support)>=240
    act=[F(0),F(0)]
    hist={k:[] for k in routes}
    A0={k:F(0) for k in routes};cells=[]
    for j,(z,actions,(pair,joint,m)) in enumerate(rows):
        assert j<128 and z['dt']==1/(128*nu*K*K)
        assert 0<=joint[0]<=pair[0]<=z['g'] and 0<=joint[1]<=pair[1]<=z['H']
        assert m>=0
        for i in range(2):act[i]+=actions[i]
        cell={k:z[k] for k in ('r0','r1','dt','amps','n','outside2')}
        cell.update(m=m,geometry={})
        for name,(g,H) in [('original',(z['g'],z['H'])),('pair',pair),('gram',joint)]:
            A0[name],A=advance(A0[name],(g-nu)*z['dt'],z['r0']*z['dt'])
            cell['geometry'][name]=dict(g=g,H=H,A=A,a_end=A0[name])
        cells.append(cell)
        for name,t in hist.items():
            if len(t)!=j:continue
            base={'combined':'gram','square':'original'}.get(name,name)
            r=dict(cell,**cell['geometry'][base])
            b=t[-1]['end'] if t else F(0)
            if name in ('combined','square'):
                val=barrier(b,r,nu)
                if val is None:continue
                R,end,peak,theta,method=val
                assert trial(b,r,nu,R)==(end,peak,theta,method)
            else:
                val=radii(b,r,nu,CG)
                if val is None:continue
                R,end,peak,theta=val;method='norm'
            assert max(b,end)==peak<R
            t.append(dict(j=j,incoming=b,end=end,peak=peak,R=R,theta=theta,method=method))
        if prefix and all(len(t)<j+1 for t in hist.values()):break
    assert len(cells)==128 or (prefix and all(len(t)<len(cells) for t in hist.values()))
    Av=[up(act[i]/F(old[i]['B0'])) for i in range(2)] if len(cells)==128 else None
    results={}
    for name,t in hist.items():
        base={'combined':'gram','square':'original'}.get(name,name)
        res=dict(completed=len(t),peak=max((v['peak'] for v in t),default=F(0)),
                 square_wins=sum(v['method']=='square' for v in t),trace=t)
        if len(t)==128:
            assert sum(z['dt'] for z in cells)==1/(nu*K*K)
            delta=[F(0),F(0)]
            for cell,row in zip(cells,t):
                A=cell['geometry'][base]['A']; B=row['peak']
                for i,(BU,VU) in enumerate(cell['amps']):
                    cu=(4,1)[i];c=F(15,16)
                    eu=min(A,rt(cu)*B/K)
                    ha=min(rt(c)*eu,rt(max(c/4,(1-c)*cu))*B/K)
                    dd=min(c*(BU*eu+eu*eu/2),VU*ha+ha*ha/2)
                    delta[i]=max(delta[i],dd)
            S=[up(Av[i]+2*delta[i]/F(old[i]['B0'])) for i in range(2)]
            res.update(S=S,passed=[x<threshold for x in S])
        results[name]=res
    return dict(case=case,modes=len(support),cells=cells,routes=results,Av=Av,old=old,limit=threshold)

def audit(out):
    # Independent high-precision scalar solution. The proof uses the rational bounds above.
    with localcontext() as ctx:
        ctx.prec=85
        tol=D('1e-64');K=D(out['case']['K']);nu=dec(out['case']['nu']);c=D(15)/16
        for name,res in out['routes'].items():
            base={'combined':'gram','square':'original'}.get(name,name)
            a=b=D(0);delta=[D(0),D(0)]
            assert len(res['trace'])==res['completed']
            for j,row in enumerate(res['trace']):
                cell=out['cells'][j]
                g,H,A=(dec(cell['geometry'][base][k]) for k in ('g','H','A'))
                dt,r0,r1,m=(dec(cell[k]) for k in ('dt','r0','r1','m'))
                a1=transfer(a,dt*(g-nu),dt*r0)
                assert max(a,a1)<=A+tol
                a=a1
                R,top,end=(dec(row[k]) for k in ('R','peak','end'))
                assert dec(row['incoming'])==b and max(b,end)==top<R
                x=max(D(1),(D(3)*D(6)*R/(D(4)*D(7)*nu))**2)
                theta=dt*(D(2)*g/D(3).sqrt()+D(6)/7*R*x*x.sqrt()-nu*x*x)
                if row['method']=='square':
                    pred=transfer(b*b,2*theta,2*dt*(m*A*A+r1*R)).sqrt()
                else:pred=transfer(b,theta,dt*(H*A+r1))
                assert pred<=end+tol
                b=end
                for i,(bu,vu) in enumerate(cell['amps']):
                    cu=D(1 if i else 4)
                    eu=min(A,cu.sqrt()*top/K)
                    ha=min(c.sqrt()*eu,max(c/4,cu/16).sqrt()*top/K)
                    change=min(c*(dec(bu)*eu+eu**2/2),dec(vu)*ha+ha**2/2)
                    delta[i]=max(delta[i],change)
            if res['completed']==128:
                for i in range(2):
                    score=dec(out['Av'][i])+2*delta[i]/dec(out['old'][i]['B0'])
                    assert score<=dec(res['S'][i])+tol
                    assert (dec(res['S'][i])<D(29)/250)==res['passed'][i]
            else:assert 'passed' not in res and 'S' not in res

def finish(key,out):
    audit(out)
    blob=json.dumps(out,default=str,sort_keys=True,separators=(',',':'))+'\n'
    (HERE/(key+'.json')).write_text(blob)
    summary=dict(key=key,count=len(out['cells']),completed={k:r['completed'] for k,r in out['routes'].items()},
                 combined={k:v for k,v in out['routes']['combined'].items() if k!='trace'},
                 sha256=hashlib.sha256(blob.encode()).hexdigest())
    print('ADAPT_RESULT',json.dumps(summary,default=str),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    key=sys.argv[1]
    case,field,support=inputs(key)
    controls();prev.controls(case)
    finish(key,track(case,field,support,reference(case,field,support)))
