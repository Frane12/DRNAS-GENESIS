"""Independent algebra, optimiser and budget checks. No simulated limit at T."""
from fractions import Fraction as Q
import json
from pathlib import Path
import numpy as np
from signed05 import optimize

def check():
    # sqrt(6/pi)/sqrt(3), square then fourth power, with pi factored out.
    assert 4**3*Q(3,4)**2==36
    assert 2*Q(27,256)*Q(2)**2==Q(27,32)
    assert Q(1,2)-2*Q(1,8)==Q(1,4)
    rng=np.random.default_rng(1405)
    for it in range(500):
        r=rng.integers(0,51,size=int(rng.integers(1,10))).astype(float)
        k=int(rng.integers(0,58))
        sr=np.sort(r)[::-1].copy()
        m,F,num=optimize(sr,sr.cumsum(),k)
        # brute force over all nonempty subsets, including ties
        masks=np.arange(1,1<<len(r))[:,None]>>np.arange(len(r))&1
        exact=np.max((masks@np.maximum(r-k,0.))**2/(4*len(r)*masks.sum(axis=1)))
        assert abs(F-exact)<1e-10
        assert abs(m*np.maximum(r-k-m,0.).mean()-F)<1e-10
        assert 4*F<=(r**2).mean()+1e-10
        # prefix form of the submajorisation used in the estimate
        a=np.maximum(sr-k,0.);b=np.sort(rng.uniform(size=len(r)))[::-1]
        assert a@b<=2*np.sqrt(F*len(r))*np.diff(np.sqrt(np.arange(len(r)+1)))@b+1e-9
    return it+1
def get(name,n,ds):
    d=json.loads(Path(f'{name}05-{n}-{ds}.json').read_text())
    assert len(d['rows'])==160//ds+1
    assert np.allclose([r['t'] for r in d['rows']],np.arange(0,161,ds)*.005)
    return d['rows']
def budget(d,k,i,j,ds=1,moving=False):
    a=[r['k'][str(k)] for r in d[i//ds:j//ds+1]]
    v=lambda key:np.array([r[key] for r in a])
    integ=lambda x:float(np.trapezoid(x,dx=.005*ds))
    f=v('F');shift=v('shift') if moving else f*0
    net=v('signed')-shift
    true=v('actual')-shift
    delta=float(f[-1]-f[0]);work=integ(v('Pplus'))
    assert np.min(f)>=0 and np.max(np.abs(v('cond_err')))<2.e-8
    assert np.max(np.abs(net-v('Pplus')+v('Pminus')+v('Ldir')+v('Ledge')+shift))<1.e-9
    assert np.all((v('f')>=0)&(v('f')<=1))
    return dict(F0=f[0],F1=f[-1],peak=f.max(),t_peak=(i+int(np.argmax(f))*ds)*.005,delta=delta,
                Pplus=work,Pminus=integ(v('Pminus')),Ldir=integ(v('Ldir')),Ledge=integ(v('Ledge')),
                periodic_floor=integ(v('floor')),shift=integ(shift),net=integ(net),actual=integ(true),
                abs_net_error=abs(delta-integ(net)),abs_slope_error=abs(delta-integ(true)),
                integral_abs_residual=integ(abs(v('R'))),max_abs_residual=float(abs(v('R')).max()),
                positive_net=integ(np.maximum(net,0)),negative_net=integ(np.maximum(-net,0)),
                growth_samples=int((net>0).sum()),active_samples=int((f>0).sum()))
def compare(al,ds,fix,mov,mds,tag,i,j):
    k=tag[1:]
    idx=range(i,j+1,ds)
    f=np.array([(fix[t] if tag[0]=='s' else mov[t//mds])['k'][k]['F'] for t in idx])
    y=np.array([al[t//ds]['Y'] for t in idx])
    assert np.all(f<=y/4+1e-9)
    vals=[al[t//ds]['k'][tag] for t in idx]
    a=lambda key:np.array([e[key] for e in vals])
    iq=lambda z:float(np.trapezoid(z,dx=ds*.005))
    w=iq(f*f);assert w>0
    return dict(weight=w,eta4_fraction=iq(a('eta')**4*f*f)/w,
                eta_pos4_fraction=iq(a('eta_pos')**4*f*f)/w,peak_eta=a('eta').max(),
                signed=iq(a('high')),positive=iq(a('positive')),low=iq(a('low_rate')))
def main():
    report=dict(subset_tests=check(),C=27/(32*np.pi**2),a=np.sqrt(3)/8,
                necessary_mean=8*np.pi**2/27,necessary_rms=np.sqrt(8*np.pi**2/27),grids={})
    for n in (128,192,256):
        md=2 if n==256 else 1
        ad=4 if n==256 else 2
        fix=get('signed',n,1);mov=get('moving',n,md);al=get('align',n,ad)
        g=dict(fixed={},moving={},direction={})
        for i,j,lab in [(0,100,'early'),(100,160,'late')]:
            for k in (0,12,16,20):
                g['fixed'][f'{lab}_{k}']=budget(fix,k,i,j)
            for k in (0,12,16):
                g['moving'][f'{lab}_{k}']=budget(mov,k,i,j,md,True)
            for tag in ('s0','s12','s16','s20','m0','m16'):
                g['direction'][f'{lab}_{tag}']=compare(al,ad,fix,mov,md,tag,i,j)
        for i,j in [(100,136),(136,160)]:
            for k in (0,16,20):g['fixed'][f'{i}_{j}_{k}']=budget(fix,k,i,j)
        g['shift_changes_sign']=[row['t'] for row in mov if row['k']['16']['signed']>0 and row['k']['16']['full']<0]
        report['grids'][str(n)]=g
    Path('audit05.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('OK 500 independent subset tests, 3 cutoffs, fixed and moving budgets, alignment weights')
if __name__=='__main__':main()
