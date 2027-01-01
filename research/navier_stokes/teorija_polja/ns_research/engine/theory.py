"""From exact ledger elimination to a polynomial attack on local barriers."""
from fractions import Fraction as Q
import sympy as sp
from common import require, save, read, nhc
from exact import coefficients, evaluate, independent, stringify
import genesis
import nemesis
import reasoning_engine as prove

def eliminate():
    # Unprimed products are treated as separate symbols until substitution below.
    src=[dict(Ht=1,Jt=-1,Wt=1),dict(Jt=1,U=-1,HJ=4),dict(Wt=1,V=-1,HW=4),
         dict(G=1,U=-1,V=1),dict(S=1,HJ=-1,HW=1)]
    rows=[{(k,0,0):v for k,v in r.items()} for r in src]
    eng=genesis.Engine(rows,['Ht','G','S'],axes=(),max_order=0,budget=10000)
    rel,how=eng.discover()
    require(rel and genesis.verify(rows,rel),'GENESIS relation not verified')
    a=rel.row[('Ht',0,0)]
    normalized={k[0]:int(v/a) for k,v in rel.row.items()}
    require(all(v/a==normalized[k[0]] for k,v in rel.row.items()) and
            normalized==dict(Ht=1,G=-1,S=4),'unexpected GENESIS result')
    z,y,yp=sp.symbols('Z Y Ydot')
    h=y/(2*z**2)
    ht=(sp.diff(h,z)*y+sp.diff(h,y)*yp)/z
    require(sp.cancel(ht-yp/(2*z**3)+4*h*h)==0,'chain rule')
    return dict(premises=src,result=normalized,method=how,trace=rel.trace,work=eng.work,
                scope='Ht=dH/dtau, S=H(J-W)=H^2. Exact elimination conditional on balances.')

def response_elimination():
    """GENESIS eliminates two hidden totals. Audit the signed vector cross term separately."""
    src = [dict(half_Qdot=1, loss=1, total=-1, projection=-1),
           dict(total=1, pressure=-1, mixed=-1),
           dict(pressure=1, trace=-1, near=-1, far=-1)]
    rows = [{(k,0,0):v for k,v in row.items()} for row in src]
    expected = dict(half_Qdot=1, loss=1, projection=-1, mixed=-1, trace=-1, near=-1, far=-1)
    engine = genesis.Engine(rows, list(expected), axes=(), max_order=0, budget=1000)
    rel, method = engine.discover()
    require(rel and genesis.verify(rows, rel), 'response elimination failed')
    unit = rel.row[('half_Qdot',0,0)]
    require({k[0]:v/unit for k,v in rel.row.items()} == expected, 'signed response identity')
    return dict(premises=src, result=expected, method=method, trace=rel.trace,
                scope='Exact linear combination conditional on three physical balances')


def attack(poly,low,high):
    t=dict(kind='nonnegative',n=1,box=[[str(low),str(high)]],polynomial=prove.enc(poly))
    cert,mode,visits=nemesis.challenge('reasoning',t,budget=64,seconds=1)
    if not cert:
        cert=prove.run(t,seconds=2,budget=256)
    receipt=nhc.assess('reasoning',t,[cert],seconds=4)
    require(receipt['status']=='PASS' and len(receipt['verified_claims'])==1,
            'No independent polynomial certificate')
    return dict(task=t,candidate=cert,nemesis=mode,visits=visits,receipt=receipt)

def run(cfg):
    goal=eliminate()
    bank=[]
    catalog=[]
    x=sp.symbols('x')
    for dstr in cfg['shapes']:
        d=Q(dstr)
        c=coefficients(d)
        critical=c['P']/c['X']
        nu=x*critical
        y=c['P']-nu*c['X']
        yp=c['A']+nu*c['B']+nu**2*c['C']
        jet=evaluate(c,critical)
        require(jet['Y']==0 and jet['Ydot']>0,'no transversal crossing')
        # Independent exact check at three points determines the quadratic.
        for f in (Q(0),Q(1,2),Q(1)):
            r=evaluate(c,critical*f)
            require(independent(d,critical*f)==(r['Y'],r['Ydot']),'two jet computations disagree')
        lower=jet['Ydot']/2
        positivity=attack(sp.Poly(yp-lower,x),0,1)
        require(positivity['candidate']['status']=='CERTIFIED_NONNEGATIVE','positivity')
        attacks=[]
        for lam in cfg['barriers']:
            # G <= lambda H^2, equivalently lambda Y^2 - 2 Z Ydot >= 0
            test=attack(sp.Poly(lam*y*y-2*c['Z']*yp,x),Q(1,2),Q(63,64))
            if test['candidate']['status']=='CERTIFIED_COUNTEREXAMPLE':
                f=Q(test['candidate']['proof']['point'][0])
                r=evaluate(c,critical*f)
                require(r['H']>0 and r['G']>lam*r['H']**2,'bad mapping')
            attacks.append(dict(lam=lam,**test))
        bank.append(dict(d=dstr,coefficients=stringify(c),at_balance=stringify(jet),
                         Ydot_lower=str(lower),positive=positivity,barriers=attacks))
        for f in (Q(1),Q(1,2),Q(3,4),Q(7,8),Q(15,16),Q(31,32),Q(63,64),Q(9,8)):
            catalog.append(dict(d=dstr,fraction=str(f),**stringify(evaluate(c,critical*f))))
    # For a=(1,0,0), b=(x,1,0), |a+b|²-|a|²-|b|²=2x. The sign is not fixed.
    cross = attack(sp.Poly(2*x, x), Q(-1), Q(1))
    require(cross['candidate']['status']=='CERTIFIED_COUNTEREXAMPLE', 'cross-term control')
    return dict(genesis=goal, response=response_elimination(), interference_control=cross,
                families=bank,catalog=catalog,
                scope='Exact T3 initial derivatives and rational polynomial intervals only')

def audit(result):
    require(nhc.digest(result['response']) == nhc.digest(response_elimination()), 'response trace')
    c = result['interference_control']
    x = sp.symbols('x')
    require(c['task']==dict(kind='nonnegative', n=1, box=[['-1','1']],
                            polynomial=prove.enc(sp.Poly(2*x,x))), 'cross-term premises')
    receipt = nhc.assess('reasoning', c['task'], [c['candidate']], seconds=5)
    require(receipt == c['receipt'] and receipt['status']=='PASS'
            and c['candidate']['status']=='CERTIFIED_COUNTEREXAMPLE', 'cross-term NHC')
    for family in result['families']:
        for t in [family['positive'],*family['barriers']]:
            r=nhc.assess('reasoning',t['task'],[t['candidate']],seconds=5)
            require(r==t['receipt'] and r['status']=='PASS','failed NHC replay')
