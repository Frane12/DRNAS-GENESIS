"""Audit snapshots, budget signs, matched times, resolution, and time discretization."""
import json,csv
from pathlib import Path
import numpy as np
from fractions import Fraction as R
def read(p):return json.loads(Path(p).read_text())
def data(n,mu,sub=1):return read(f'restart06-{n}-{abs(mu)}-{int(np.sign(mu))}-{sub}.json')
def reduced(x):
    v=x['rows'];w=x['checks192']
    p=max(v,key=lambda e:e['F'])
    assert len(v)==33 and np.allclose([e['t'] for e in v],np.arange(128,161)*.005)
    assert np.all(np.diff([r['E'] for r in v])<0)
    assert np.sign(v[0]['slope'])==np.sign(v[0]['net'])==np.sign(w[0]['net'])
    return dict(n=x['n'],sign=x['sign'],nu=x['nu'],dt=x['dt'],E0=v[0]['E'],F0=v[0]['F'],Fmax=p['F'],
                t_Fmax=p['t'],rho_max=max(e['peak'] for e in v),first_empty=next((e['t'] for e in v if e['active']==0),None),
                net=v[0]['net'],slope=v[0]['slope'],dense_start=w[0],
                dense_max_abs_diff=max(abs(w[j]['F']-v[8*j if j<3 else 32]['F']) for j in range(4)))
def diagnostics():
    # 2*(27/256)*(1/sqrt(12 pi))^4, stripping the pi^(-2) factor
    assert 2*R(27,256)*R(1,12)**2==R(3,2048)
    report=dict(runs=[],convergence={},matched={},paired_intervals={},coefficient=3/(2048*np.pi**2))
    csvrows=[]
    for mu in (90,100,115,-100):
        a,b,c=data(192,mu),data(192,mu,2),data(256,mu)
        for x in (a,b,c):
            report['runs'].append(reduced(x))
            for r in x['rows']:
                csvrows.append([x['n'],x['dt'],x['nu'],x['sign']]+[r[k] for k in ('t','E','peak','F','h','active','f','slope')])
        delta=lambda l,r,key:max(abs(t[key]-z[key]) for t,z in zip(l['rows'],r['rows']))
        report['convergence'][mu]=dict(max_F_space=delta(a,c,'F'),max_F_time=delta(a,b,'F'),
            max_peak_space=delta(a,c,'peak'),max_peak_time=delta(a,b,'peak'),
            relative_Fmax_space=reduced(a)['Fmax']/reduced(c)['Fmax']-1)
        if mu in [115,-100]:assert np.all(np.diff([r['F'] for r in c['rows']])<=0.)
    for n,sub in [(192,1),(192,2),(256,1)]:
        rr=[data(n,mu,sub)['rows'][0] for mu in (90,100,115,-100)]
        for k in ('E','F','unit_loss','h','active','peak'):assert np.ptp([r[k] for r in rr])<1e-12
        assert abs(rr[-1]['P']+rr[1]['P'])<1e-12
        assert abs(rr[1]['P']-rr[0]['P'])<1e-12
        assert rr[1]['net']>0 and rr[2]['net']<0
    for n,k in [(192,192),(256,192),(256,256)]:
        r=read(f'balance06-{n}-{k}.json')
        a,b=r[1],r[3]
        assert a['net']>0>b['net'] and a['actual']>0>b['actual']
        report['matched'][f'{n}-{k}']=dict(rates=r,
            rel_volume=b['volume_fraction']/a['volume_fraction']-1,rel_F=b['F']/a['F']-1,
            rel_stretch=b['alpha']/a['alpha']-1,rel_visc=b['loss']/a['loss']-1,
            loss_fraction_of_rate_change=(b['loss']-a['loss'])/(a['net']-b['net']))
    for n in [192,256]:
        a=read(f'signed05-{n}-1.json')['rows']
        out=[]
        for width in [4,8,12,16,20,24]:
            sides=[]
            for j in [136-width,136]:
                rows=[z['k']['20'] for z in a[j:j+width+1]]
                avg=lambda k:float(np.trapezoid([z[k] for z in rows],dx=1/width))
                sides.append([avg('P'),avg('Ldir')+avg('Ledge')])
            p,l=sides[0];pp,ll=sides[1]
            assert p>l and pp<ll
            out.append(dict(half_width=.005*width,early=sides[0],late=sides[1],rel_stretch=pp/p-1,rel_loss=ll/l-1))
        report['paired_intervals'][n]=out
    report['Fmax_ratio']=reduced(data(256,90))['Fmax']/reduced(data(256,100))['Fmax']
    report['peak_ratio']=reduced(data(256,90))['rho_max']/reduced(data(256,100))['rho_max']
    with open('restart06.csv','w',newline='') as f:
        csvw=csv.writer(f,lineterminator='\n')
        csvw.writerow(['cutoff_like','dt','nu','sign','t','energy','peak','F20','H','count128','volume_fraction','Fdot'])
        csvw.writerows([[format(z,'.13g') for z in r] for r in csvrows])
    Path('audit06.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('Checks passed for 12 numerical branches including reused baseline, matched rates, sign and resolution.')
    print(report['convergence']);print(report['Fmax_ratio'],report['peak_ratio'])
if __name__=='__main__':diagnostics()
