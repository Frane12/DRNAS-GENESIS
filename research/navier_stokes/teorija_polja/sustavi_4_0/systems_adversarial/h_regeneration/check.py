"""Recompute all record integrals, compare signed decompositions, report failed controls."""
import hashlib
import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
from blocks import history, LOG2
from spectral import large
from more import trials, pilots

write='--write' in sys.argv
def export(name,text):
    if write:
        Path(name).write_text(text)
    else:
        assert Path(name).read_text()==text, 'Stale '+name

def close(x,y,tol=1.e-10):
    np.testing.assert_allclose(x,y,rtol=tol,atol=tol)
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

params={s[0]:s for s in large}
pilot={s[0]:s for s in trials+pilots}
def details(n):
    if n in params:
        name,k,m,nu,eps,beta,phase,dt,T,sample,save,shift,*depth=params[n]
        return 'Galerkin', f'{k}/{m}/{depth[0] if depth else k}',dt,T
    if n.startswith('inv'):
        return '2D3C',n[3:5],.0125 if 'half' in n else .025,29.
    tag,k,variant=n.split('_')
    if tag=='ref':return 'MAC',k,.00625 if variant=='half' else .0125,9.
    return 'MAC',k,pilot[tag][6]/int(variant),pilot[tag][5]

rows=json.loads(Path('histories.json').read_text())
ledger={(r['name'],r['scale']):r for r in rows}
assert set(n for n,s in ledger if s==1)=={p.stem for p in Path('data').glob('*.csv')}
table=pd.read_csv('blocks.csv')
assert len(table)==sum(len(r['blocks']) for r in rows)
def status(n,b):
    if n in ['deepB','deepBshift']:return 'FAIL_OVERFLOW_PREFIX'
    if not b['complete']:return 'OPEN'
    J=b['J']
    if (n.startswith(('long','jet','mix','deep')) and J>=2 and not (n.startswith('long') and J==2)):
        return 'FAIL_REFINEMENT'
    if b['tail_max']>.02:return 'REFINE_TAIL'
    if '_24_' in n or '_32_' in n or n=='pulseC':return 'PILOT'
    if n.startswith('inv'):return 'NUMERICAL_2D3C'
    return 'NUMERICAL'

out=[]
for (n,scale),r in ledger.items():
    p=Path('data')/(n+'.csv')
    method,k,dt,T=details(n)
    h=history(p,scale=scale)
    if n not in ['deepB','deepBshift']:close(h['end']*scale,T)
    else:close(h['end']*scale,14.)
    close(h['hits'],r['hits'])
    assert len(h['blocks'])==len(r['blocks'])
    for b,y in zip(h['blocks'],r['blocks']):
        J=b['J']
        row=table.loc[(table.name==n)&(table.scale==scale)&(table.J==J)].iloc[0]
        for field in ['L','delta','mass','I1','I3','tail_max','off_in','energy_else','slow','work']:
            close(b[field],y[field])
            close(b[field],row[field])
        close(b['I1'],b['early']+b['on_in']+b['off_in']+b['initH']-b['edgeH'])
        close(b['I1'],b['initH']+b['on']+b['off']-b['edgeH'])
        close(b['I3'],b['initA']+b['work']-1.5*(b['area']-b['slow'])-b['delta']-b['edgeA'])
        close(b['F_net'],np.add(b['F_up'],b['F_loss']))
        if b['complete']:
            close(1.5*b['area'],9*J*LOG2/4)
            assert b['delta']>=-1.e-11 and b['price']>0
            close(b['energy_front'],b['price']+b['clip_loss']+b['jensen_gap'])
            if status(n,b) in ('NUMERICAL','NUMERICAL_2D3C'):
                assert b['energy']+1e-10>=b['price']
                assert max(abs(b['err1']),abs(b['err3']),abs(b['mass']-1))<.001,(n,J)
        else:
            assert b['price'] is None
        out.append(dict(name=n,scale=scale,method=method,cut=k,dt=dt/scale,nu=r['nu'],
                        J=J,complete=b['complete'],status=status(n,b),t=b['end'],L=b['L'],
                        delta=b['delta'],err1=b['err1'],err3=b['err3'],tail=b['tail_max'],
                        div=r['div'],divf=r['divf'],Ferror=r['Ferror'],Yerror=r['Yerror'],
                        Eerror=r['Eerror'],Zerror=r['Zerror'],sha256=digest(p)))

# Independent external numerical targets in the priority document.
for n,expected in [('ref_64_base',[1.15617,3.76548,3.87536,5.41973,1.050225,.246759]),
                   ('ref_96_base',[1.15590,3.75415,3.87078,5.41678,1.054430,.246640]),
                   ('ref_96_half',[1.15590,3.75414,3.87078,5.41678,1.054430,.246640])]:
    r=ledger[n,1]; a=r['returns'][0]; b=r['blocks'][0]
    actual=[r['H_early'],r['hits'][2],a['start'],a['end'],b['L'],b['delta']]
    assert max(abs(np.subtract(actual,expected)))<.001 and a['start']>b['end']
    assert len(r['hits'])==3
close(ledger['ref_96_half',1]['returns'][0]['F'],[.025408,-.083369,.057961],1.e-6)
for n in ['pulseA','pulseB','pulseBhalf','pulseC']:
    r=ledger[n,1]
    assert 2<r['blocks'][0]['off_front_time']<2.2
    assert ledger[n,.02]['blocks'][0]['off_in']>.25
    d=pd.read_csv('fresh_'+n+'.csv')
    assert len(d)==29 and max(d.jerk_error)<1e-10 and max(d.sigma_error)<1e-10
    close(d.R_fresh,d.strain+d.pressure+d.comm-d.D0)
    close(d.R_h_trap,d.B_NN+d.B_vv+d.B_Nv+d.B_vN+d.ell_N+d.ell_v-d.D0)
    close(d.R_Gal,d.R_exact_field+d.cut)
for s in ['.025','.0125']:
    t=json.loads(Path('order_'+s+'.json').read_text())
    close(t['one_slot'],t['N_late']+t['nu_late'])
    assert t['N_late']>0>t['nu_late'] and t['two_slots']<0
    if s=='.025':
        f=pd.read_csv('fresh_pulseA.csv')
        close(t['one_slot'],f.loc[f.t==3.75,'B_Nv'].item())
for n in ['quickA','quickB','quickBtime','quickBhalf','quickC']:
    r=ledger[n,1]; b=r['blocks'][1]
    assert b['complete'] and b['off_front_time']>4 and len(r['hits'])==5
    assert len([a for a in r['returns'] if b['start']<a['start']<a['end']<b['end']])>=3
    c=ledger[n,.005]['blocks'][1]
    assert c['initH']==c['initA']==0 and c['off_in']>.02
    close(c['end']*.005,b['end'],1.e-8)
conv=[]
for left,right,count in [('ref_64_base','ref_96_base',1),('ref_96_base','ref_96_half',1),
        ('pulseA','pulseB',1),('pulseB','pulseBhalf',1),
        ('long4','long5',3),('long5','long5half',3),('inv48','inv72',3),('inv72','inv72half',3),
        ('jet_48_1','jet_64_1',3),('jet_48_1','jet_48_2',3),
        ('mix_48_1','mix_64_1',2),('mix_48_1','mix_48_2',2),('deepA','deepBhalf',2),
        ('quickA','quickB',2),('quickB','quickBtime',2),('quickBtime','quickBhalf',2),
        ('quickBtime','quickC',2)]:
    x,y=ledger[left,1],ledger[right,1]
    for i in range(count):
        b,c=x['blocks'][i],y['blocks'][i]
        J=b['J']
        if not b['complete'] or not c['complete']:
            conv.append(dict(left=left,right=right,J=J,comparison='OPEN'))
            continue
        rel=max(abs(x['hits'][k]/y['hits'][k]-1) for k in range(1,2*J+1))
        diff=abs(c['L']-b['L'])
        ok=rel<=.01 and diff<=.01
        if left.startswith(('ref','quick','inv','pulse')):assert ok
        conv.append(dict(left=left,right=right,J=J,comparison='WITHIN' if ok else 'FAIL',
                         max_rel_hit=rel,L_abs=diff,delta_abs=abs(b['delta']-c['delta']),
                         left_tail=b['tail_max'],right_tail=c['tail_max']))
export('status.csv',pd.DataFrame(out).to_csv(index=False,float_format='%.10g'))
export('convergence.csv',pd.DataFrame(conv).to_csv(index=False,float_format='%.10g'))
print('Recomputed',len(set(n for n,s in ledger)),'histories,',len(rows),'including rescalings,',len(out),'block rows.')
print(pd.DataFrame(out).groupby('status').size().to_string())
print('Reference, signed identities, crossings, pressure, jerk and chronological tests checked.')
