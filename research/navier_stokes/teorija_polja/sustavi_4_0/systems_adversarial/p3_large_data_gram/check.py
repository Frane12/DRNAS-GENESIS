"""Audit saved or newly computed runs. Only the standard library is needed."""
from pathlib import Path
import math, json, csv
if not __debug__:
    raise RuntimeError("Run without -O so assertions are active")
root = Path(__file__).parent
config = [(8,200,20,65),(8,200,40,97),(12,400,20,97),(12,400,40,145),
          (12,400,80,145),(12,800,160,161),(12,1600,320,161),(16,800,160,193)]
def near(a,b,tol=2e-12):
    assert abs(a-b)<tol, (a,b)
def audit(K,N,I,M):
    f=root/("block_%d_%d_%d_%d.json"%(K,N,I,M))
    out=json.loads(f.read_text())
    rows=out['rows']; s=out['summary']; w=s['weighted']; nu=s['nu']
    assert [s[x] for x in ('K','N','I','M')]==[K,N,I,M]
    assert len(rows)==I+1 and nu==.02 and s['T']==1
    def simpson(fn):
        return math.fsum(fn(row)*(1 if i in (0,I) else 4 if i%2 else 2)
                         for i,row in enumerate(rows))/(3*I)
    def midpoint(fn):
        return math.fsum(fn(row) for row in rows[1::2])*2/I
    for i,r in enumerate(rows):
        near(r['t'],i/I)
        near(r['b2'],math.exp(-4*nu*r['t'])/2)
        assert r['F']>=2*(149/25-269/300)*nu**2*r['X']-1e-12
        assert r['Dg']>=r['Dm']-1e-13 and r['Dm']>=r['Dpar']-1e-13
        near(r['angular_margin'],r['Dg']+r['Dm']-(47*r['Dm']+93*r['Dpar'])/36)
        assert r['angular_margin']>0 and abs(r['div_weight'])<3e-8
        assert r['passive_def']<1e-12 and r['work_def']<1e-12
        assert r['snap49']['rank']==(48 if i<I else 41)
    near(s['action'],simpson(lambda r:r['b2']))
    near(s['action'], -math.expm1(-4*nu)/(8*nu),1e-11)
    near(s['J3'],simpson(lambda r:r['J3']))
    near(s['absJ3'],simpson(lambda r:abs(r['J3'])))
    near(s['price'],nu*simpson(lambda r:r['Dg']+r['Dm']))
    near(s['workC3'],simpson(lambda r:r['C3prime']))
    for name in ('C3','L3'):
        near(s['delta'+name],rows[-1][name]-rows[0][name])
    near(s['def_L3'],abs(s['deltaL3']+s['price']-s['J3']))
    near(s['def_C3'],abs(s['deltaC3']-s['workC3']))
    assert max(s['def_L3'],s['def_C3'])<1e-6
    assert s['deltaL3']<0<s['deltaC3']
    assert w['weight_pair_def']<1e-12
    near(s['windows']['1'],s['block49']['fraction'])
    near(s['block49']['fraction'],s['poly']['0']['fraction'])
    result=dict(K=K,N=N,I=I,M=M,snap0=s['snapshot0']['fraction'],
                snapT=rows[-1]['snap49']['fraction'],J3=s['J3'],price=s['price'],
                deltaL3=s['deltaL3'],deltaC3=s['deltaC3'],
                err_L3=s['def_L3'],err_C3=s['def_C3'])
    for a,prefix,weight in [(s,'plain_',lambda r:r['b2']),(w,'gram_',lambda r:nu*r['b2']/r['F'])]:
        near(a['action'],simpson(weight))
        loc=lambda r:weight(r)*r['snap49']['fraction']
        near(a['local'],simpson(loc)/a['action'])
        result[prefix+'action']=a['action']
        prev=0
        for d in range(5):
            p=a['poly'][str(d)]
            assert p['rank']==48*(d+1)
            near(p['fraction'],p['fraction_tol_1e7'])
            assert prev < p['fraction'] <= a['local']+1e-12
            prev=p['fraction']
            result[prefix+'d'+str(d)]=prev
        result[prefix+'local_simpson']=a['local']
        # The projection loses rank at T. Compare against an open rule.
        result[prefix+'local_midpoint']=midpoint(loc)/midpoint(weight)
        result[prefix+'block51']=a['block51']['fraction']
    return result
if __name__=="__main__":
    table=[audit(*c) for c in config]
    for r in table:
        for i in range(5): r['adjusted_d'+str(i)]=''
    for index in (4,5):
        row=table[index]
        adj=json.loads((root/('adjusted_%d_%d_%d_%d.json'%config[index])).read_text())
        near(row['gram_action'],adj['action'])
        for d in range(5):
            p=adj['adjusted'][str(d)]
            near(row['gram_d'+str(d)],adj['original'][str(d)]['fraction'])
            near(p['fraction'],p['fraction_tol_1e7'])
            assert p['rank']==48*(1+d)
            assert row['gram_d'+str(d)]<p['fraction']<=row['gram_local_simpson']
            row['adjusted_d'+str(d)]=p['fraction']
    assert abs(table[4]['adjusted_d4']-table[5]['adjusted_d4'])<.00005
    for r in table:
        print(r['K'],r['I'],*(f"{r[k]:.8f}" for k in ('snap0','plain_d0','plain_d4','gram_d0','gram_d4','gram_local_midpoint')))
    for key in ('plain_d0','plain_d4','gram_d0','gram_d4'):
        assert abs(table[5][key]-table[6][key])<1e-5
        assert abs(table[5][key]-table[7][key])<.003
    assert table[5]['err_L3']<5e-11 and table[5]['err_C3']<1e-11
    with (root/'convergence.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=table[0].keys())
        writer.writeheader()
        writer.writerows(table)
    print("PASS",len(table),"runs, balances, weights, ranks, convergence checks")
