"""Aggregate runs, independently compare the reduced lattice with the earlier Cartesian solver."""
import json,sys,math
from pathlib import Path
import numpy as np
from lattice02 import Grid,cross
from curvature02 import eta
from scipy import fft
def load(k):return json.loads(Path(k+'.json').read_text())
def fullcheck(key,r,n):
    # Rebuild Cartesian vorticity at original NS04 output times from the shifted coefficients.
    path=Path(f'core-original-{n}-{60 if n==128 else 200}.json')
    if not path.exists():path=Path(__file__).resolve().parent.parent/'VORTEX-DECAY01'/path
    ref=json.loads(path.read_text())
    a=np.load(key+'.npz')['v']
    g=Grid(n)
    out=[]
    k=g.k.astype(int)
    # Compress first along c. Fill in the c<0 partners before selecting physical kz>=0.
    m=g.L[:,2]>0
    kk=np.column_stack([k,-k[:,m]])
    ok=kk[2]>=0
    idx=np.ravel_multi_index(tuple(kk[:,ok]),(n,n,n//2+1),mode='wrap')
    assert len(set(idx.tolist()))==len(idx)
    z=(-1j)**((g.L[:,0]+g.L[:,2])%4)
    for it in [0,20,40,50,60]:
        om=-cross(g.k,a[it])*z
        f=np.zeros((3,n,n,n//2+1),complex)
        f.reshape(3,-1)[:,idx]=np.column_stack([om,om[:,m].conj()])[:,ok]
        w=fft.irfftn(f,axes=(-3,-2,-1),norm='forward')
        rho=np.sqrt(np.einsum('i...,i...->...',w,w))
        base=ref['rows'][it//ref['stride']]
        out.append([abs(r[it]['energy']-base['E']),abs(rho.max()-base['omega_max']),
             abs(.5*np.mean(np.maximum(rho-12,0)**2)-base['core']['12']['Z'])])
    assert np.max(out)<1.e-9,out
    return np.max(out,axis=0).tolist()
def one(key):
    b=load(key);rows=b.pop('rows');dt=b['dt'];n=b['n']
    def at(t):return rows[round(t/dt)]
    def val(t,k,j=4):return at(t)[k][j]
    ts=np.array([q['t'] for q in rows])
    assert all(x['energy']<=y['energy']+1e-10 for x,y in zip(rows[1:],rows))
    assert np.max([q['eerr']for q in rows])<1e-9
    t0=.5;u=val(.5,'rho');s=val(.5,'slope')
    bounds=dict(eta=eta,peak=u*(1+2*(s/u)**2/eta)**.25,stop=t0+math.atan(s/(u*math.sqrt(eta)))/(u*math.sqrt(eta)))
    t=ts[(ts>=.5-1e-8)&(ts<=.8+1e-8)]
    rr=np.array([val(i,'rho') for i in t]);j=int(rr.argmax())
    assert 0<j<len(rr)-1
    deriv=[val(i,'slope') for i in t]
    idx=np.flatnonzero(np.array(deriv)<=0)[0]
    stop=t[idx-1]+dt*deriv[idx-1]/(deriv[idx-1]-deriv[idx])
    interval=ts[(ts>=.5-1e-8)&(ts<=.68+1e-8)]
    rates=[float(np.trapezoid([val(i,k) for i in interval],interval)) for k in ('alpha','loss','res')]
    b.update(bounds=bounds,actual_peak=float(rr[j]),peak_time=float(t[j]),slope_root=float(stop),
            log_change=math.log(val(.68,'rho')/u),integrals=rates,
            error=math.log(val(.68,'rho')/u)-rates[0]+rates[1]-rates[2],
            max_gap_grid4=max(abs(at(i)['top']-val(i,'rho')) for i in interval),
            max_abs_R=max(abs(val(i,'res')) for i in interval),
            selected=[{k:at(t)[k] for k in ['t','top','arg','Z','energy']}|
                       {k:[val(t,k,j) for j in (7,4)] for k in ['rho','alpha','loss','res','slope']}
                       for t in (.4,.48,.49,.5,.6,.68,.8)])
    if dt==.01 and n<=128:b['cartesian_errors']=fullcheck(key,rows,n)
    if Path('curve-'+key+'.json').exists():
        q=load('curve-'+key)
        b['jet']=[dict(t=r['t'],chi=r['chi'][4],**r['split4']) for r in q if 'split4'in r]
        if len(q)>5:
            b['min_sampled_chi']=min(r['chi'][4] for r in q if .5<=r['t']<=.8)
            b['failure_early']=[r['chi'][4]for r in q if abs(r['t']-.4)<1e-8][0]
    if Path('traces-'+key+'.json').exists():
        p=load('traces-'+key)
        b['tracer_groups']=p['groups'];b['sym_error']=p['max_symmetry_error']
    return b
if __name__=='__main__':
    data=[one(p.stem) for p in sorted(Path('.').glob('lat-*.json'))]
    print([(d['n'],d['dt'],d['peak_time'],d['slope_root'],d['actual_peak'],d['max_abs_R'],d.get('cartesian_errors'))for d in data])
    out=dict(order_of_centers=[7,4],integrals=['alpha','loss','res'],cartesian_errors=['E','max_rho','Z12'],runs=data)
    Path('review02.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
