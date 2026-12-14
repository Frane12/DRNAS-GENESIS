"""CORE focused reanalysis of H02, H03 and H12 after HOLDOUT33.
Unforced normalized mean-zero T^3, full residual. This is post-selection.
See README.md for the trace-free estimate. No new blind benchmark.
"""
from pathlib import Path
import sys, json, hashlib, argparse
BASE = Path(__file__).resolve().parent
PARENT = BASE.parent/'RAW-HOLDOUT-SEGMENT33'
sys.path.insert(0, str(PARENT))
import check33 as prev
from check33 import F, up, rt, advance, threshold, q2, Q

CS = F(6,7)
CG = rt(F(4,3))
TARGETS = {'H02':61, 'H03':55, 'H12':0}

def shift(r, nu):
    # max_{x>=1} CS*r*x^(3/2) - nu*x^2
    z = CS*r
    if 3*z <= 4*nu:
        return z-nu
    return 27*z**4/(256*nu**3)

def controls():
    assert 4*F(22,7)**2 < 9*6*CS**2
    assert CG**2 >= F(4,3)
    assert Q == 9*10**18 and threshold == F(29,250)
    for i in range(41):
        nu = F(1+i%3,200)
        r = F(i,500)
        k = shift(r,nu)
        for j in range(60):
            y=1+F(j,9)
            assert CS*r*y**3-nu*y**4 <= k
        if 3*CS*r>4*nu:
            y=3*CS*r/(4*nu)
            assert k == CS*r*y**3-nu*y**4
        else:
            assert k == CS*r-nu
    assert prev.lattice_certificate()

def radii(start, z, nu, growth):
    # A proposal alone has no proof value. Check strict comparison afterwards.
    h=z['dt']
    f=z['H']*z['A']+z['r1']
    probe=up(start+h*f)
    eps=F(1,10**18)
    for ratio in (F(1001,1000),F(101,100),F(103,100),F(107,100),
                  F(9,8),F(5,4),F(3,2),F(2),F(3),F(4),F(8)):
        r=up(probe*ratio+eps)
        arg=h*(growth*z['g']+shift(r,nu))
        if arg>4:break
        end,peak=advance(start,arg,h*f)
        if peak<r:
            for _ in range(2):
                new=up(peak+eps)
                if new>=r:break
                arg2=h*(growth*z['g']+shift(new,nu))
                alt,loc=advance(start,arg2,h*f)
                if loc>=new or alt>end:break
                r,end,peak,arg=new,alt,loc,arg2
            return r,end,peak,arg
    return None

def strain(case,data,old,Av,improved=True):
    K=case['K']; nu=F(case['nu'])
    growth=CG if improved else F(2)
    B=peak=F(0);delta=[F(0),F(0)];trace=[]
    for j,z in enumerate(data):
        result=radii(B,z,nu,growth)
        if result is None:
            return dict(certified=False,completed_cells=j,trace=trace,
                        incoming_E1=str(B),peak_E1=str(peak),failed_cell=j)
        cap,end,local,arg=result
        assert B<=local<cap and end<=local
        trace.append(dict(j=j,incoming=str(B),end=str(end),cap=str(cap),
                          local=str(local),exponent=str(arg)))
        B=end;peak=max(peak,local)
        # Reuse the two donor estimates, exactly as in SEGMENT31.
        for i,(BU,VU) in enumerate(z['amps']):
            cu=(4,1)[i]
            c=F(15,16);rho=1-c
            eu=min(z['A'],rt(cu)*local/K)
            ha=min(rt(c)*eu,rt(max(c/4,rho*cu))*local/K)
            dd=min(c*(BU*eu+eu*eu/2),VU*ha+ha*ha/2)
            delta[i]=max(delta[i],dd)
    ss=[up(Av[i]+2*delta[i]/F(old[i]['B0'])) for i in range(2)]
    return dict(certified=True,completed_cells=len(data),E1=str(peak),
                terminal_E1=str(B),S=list(map(str,ss)),passed=[x<threshold for x in ss],trace=trace)

def check_trace(result, data, nu, growth):
    B=F(0)
    for j,row in enumerate(result['trace']):
        z=data[j]
        cap=F(row['cap'])
        theta=(growth*z['g']+shift(cap,nu))*z['dt']
        end,peak=advance(B,theta,(z['H']*z['A']+z['r1'])*z['dt'])
        assert row['j']==j and F(row['incoming'])==B and F(row['exponent'])==theta
        assert F(row['end'])==end and F(row['local'])==peak<cap
        B=end
    assert len(result['trace'])==result['completed_cells']
    assert result['certified']==(len(result['trace'])==len(data))
    if result['certified']:
        assert [F(x)<threshold for x in result['S']]==result['passed']

def analyze(case,field,support,data,act,pos,nm):
    nu=F(case['nu']);K=case['K'];prm=(case['id'],F(0),F(0),K,nu)
    old=prev.donors(field,K)
    Av=[up(act[i]/F(old[i]['B0'])) for i in range(2)]
    base=prev.dynamic(prm,data,old,Av,True)
    base['completed_cells']=len(base['trace'])
    if len(data)==128:
        expected=[128,61,55,128,30,5,35,10,5,16,8,0][int(case['id'][1:])-1]
        assert base['completed_cells']==expected
        assert base['certified']==(expected==128)
    routes={'baseline':base}
    for mode,cg in [('self',F(2)),('joint',CG)]:
        result=strain(case,data,old,Av,improved=mode=='joint')
        check_trace(result,data,nu,cg)
        routes[mode]=result
    metrics={key:str(up(sum(x[key]*x['dt'] for x in data))) for key in ('r0','r1','g','H')}
    metrics['HA']=str(up(sum(x['H']*x['A']*x['dt'] for x in data)))
    for k,r in routes.items():
        assert r['completed_cells']==len(r['trace'])
        assert all(F(t['incoming'])<F(t['cap']) and F(t['end'])<=F(t['local'])<F(t['cap']) for t in r['trace'])
        assert all(F(t['incoming'])==F(r['trace'][j-1]['end'] if j else 0) for j,t in enumerate(r['trace']))
    return dict(cells=len(data),modes=len(support),outputs=nm,metrics=metrics,Av=list(map(str,Av)),donors=old,
                support=sorted(support),positive=pos,routes=routes)

def summary(o):
    r=o['comparison']
    a=dict(case=o['case']['id'],modes=r['modes'],I1=r['metrics']['r1'])
    for k,v in r['routes'].items():
        a[k]=dict(completed=v['completed_cells'],passed=v.get('passed'),peak=v.get('E1',v.get('peak_E1')),S=v.get('S'))
    return a

def run(code):
    controls()
    p=(PARENT/'protocol.json').read_bytes()
    assert hashlib.sha256(p).hexdigest()=='d8dbfe88a4306b2124e9357df35dd56b33fced8a5ca5d8b440a53af6b0dec324'
    assert hashlib.sha256((PARENT/'check33.py').read_bytes()).hexdigest()=='075ca3bf097f2e51df5cf0d5f7bc1a4df17dd7ec5e180a608a3bbfc58d6917fb'
    case=json.loads(p)['cases'][int(code[1:])-1]
    assert case['id']==code
    prev.controls(case)
    field=prev.initial_general(case)
    s0=prev.first_support(field,16)
    omitted=prev.make_cells(case,field,64,s0)[3]
    s=prev.enrich(s0,omitted,16)
    data,act,pos,_,nm=prev.make_cells(case,field,128,s)
    assert sum(z['dt'] for z in data)==1/(F(case['nu'])*case['K']**2)
    comparison=analyze(case,field,s,data,act,pos,nm)
    o=dict(scope='Post-hoc T3 full residual. No independent holdout or R3 conclusion.',
           case=case,threshold=str(threshold),comparison=comparison,
           cells=[{k:str(z[k]) for k in ('dt','g','H','r0','r1','A')} |
                  {'amps':[[str(a),str(b)] for a,b in z['amps']]} for z in data])
    print('FOCUS_RESULT',json.dumps(summary(o)),flush=True)
    (BASE/('power_'+code+'.json')).write_text(json.dumps(o,indent=2)+'\n')

def aggregate(directory):
    rows=[]
    for i in range(1,13):
        code='H%02d'%i
        o=json.loads((directory/('power_'+code+'.json')).read_text())
        assert o['case']['id']==code and len(o['cells'])==128 and F(o['threshold'])==threshold
        rows.append(summary(o))
    passed={k:[r['case'] for r in rows if r[k]['passed']==[True,True]]
            for k in ('baseline','self','joint')}
    assert passed['baseline']==['H01','H04']
    print('FOCUS_SUMMARY',json.dumps(passed),flush=True)
    out=dict(scope='T3 post-hoc repeat of HOLDOUT33. Failed comparison is inconclusive.',rows=rows,passed=passed)
    (BASE/'summary35.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    args=parser.add_mutually_exclusive_group(required=True)
    args.add_argument('--case',choices=['H%02d'%i for i in range(1,13)])
    args.add_argument('--aggregate',type=Path)
    opt=parser.parse_args()
    if not __debug__:raise RuntimeError('Assertions required')
    if opt.case:run(opt.case)
    else:aggregate(opt.aggregate)
