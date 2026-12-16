"""Check the supplied tables without re-running the costly 3D evolutions."""
import csv,sys,math
from pathlib import Path
import numpy as np
from late import certificate
from scipy.integrate import simpson
from scipy.special import jv
from numpy.testing import assert_allclose as ac
P=Path(__file__).parent
def read(name):
    with (P/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))
def num(rows,key):return np.array([float(r[key]) for r in rows])
def main():
    if not __debug__: raise RuntimeError("Run without -O to enable all assertions.")
    certificate()
    eu=read('data/euler')
    assert len(eu)==105
    ramp=[r for r in eu if float(r['width'])==.25]
    assert len(ramp)==21
    # Independently evaluate a DFT of the shear phase at the first eight endpoints.
    for r in ramp[:7]:
        k=np.fft.fftfreq(1024)*1024
        def coeff(t):
            return np.fft.fft(np.exp(-1j*t*np.sin(np.arange(1024)*2*np.pi/1024)))/1024
        c0,c1=(coeff(float(r[key])) for key in ('start','stop'))
        K=float(r['K'])
        ac(K*np.sum(np.clip(4*(np.sqrt(1+k*k)/K-1),0,1)*(abs(c1)**2-abs(c0)**2))/4,
           float(r['M']),atol=2e-12,rtol=0)
    full=read('data/viscous')
    assert len(full)==114
    for N in [40,64,96]:
        sub=[r for r in full if int(r['N'])==N]
        assert [sum(float(r['mu'])==m for r in sub) for m in
                [0,1e-6,1e-5,1e-4,.001,.0025,.005,.01,.02,.05]]==[7,7,7,6,4,3,2,1,1,0]
        ac(num([r for r in sub if float(r['mu'])==0.],'M'),num(ramp[:7],'M'),rtol=0,atol=3e-11)
        ac(num([r for r in sub if float(r['mu'])==.0025],'M'),[.266576,.234198,.350669],rtol=0,atol=6e-7)
    assert max(np.max(abs(num(full,col))) for col in ('err','weighted_err'))<1.2e-11
    late=read('data/late')
    assert len(late)==62 and max(num(late,'error'))<4.7e-13
    ac(num(late,'M_over_m'),num(late,'band_over_m'),atol=4.7e-13,rtol=0)
    assert min(num(late,'M_over_m'))>.14
    lv=read('data/late_viscous')
    assert len(lv)==112
    ok=[r for r in lv if int(r['complete'])]
    assert len(ok)==70 and all((float(r['d'])<=.01)==bool(int(r['complete'])) for r in lv)
    ac(num(ok,'band'),num(ok,'A'),rtol=0,atol=1e-13)
    assert max(abs(num(ok,'narrow')))==0
    for key in ('M','A','K','stop'):
        x=num(ok,key);ac(x[::2],x[1::2],atol=5e-11,rtol=0)
    assert max(abs(num(ok,'weighted_error')))<1e-11
    X=read('data/space')
    assert len(X)==16 and max(num(X,'div'))<5e-17
    for col in ('E','Y','defect'):
        x=num(X,col).reshape(4,2,2)
        ac(x[:,0,:],x[:,1,:],atol=1.4e-9,rtol=0)
    ex=[r for r in X if float(r['refinement'])==1.5 and float(r['s'])>0]
    assert np.all(np.diff(num(ex,'defect'))<0)
    ac(num(ex,'Y'),[3.119322,2.263611,2.064721,2.016107],rtol=0,atol=6e-7)
    rec=read('periodic/records')
    W=read('periodic/weighted')
    assert len(rec)==len(W)==45
    assert min(num(rec,'ratio'))>=1 and max(abs(num(rec,'net_error')))<5.2e-9
    assert max(abs(num(W,'weighted_error')))<2e-8
    for r in W:
        assert abs(float(r['A'])-float(r['H'])-float(r['B']))<2e-8
    z=[r for r in W if r['run']=='hold96' and r['cut']=='moving']
    ac(num(z,'G'),[.284156,.223471,.175030],atol=6e-7,rtol=0)
    ratio=-np.diff(num(z,'L'))[-1]/np.diff(num(z,'G'))[-1]
    assert abs(ratio-.9985)<.00005
    channels=read('periodic/channels')
    assert len(channels)==4
    for r in channels:
        p=P/'periodic'/r['run']
        a=np.loadtxt(str(p)+'_split.csv',delimiter=',',skiprows=1)
        b=np.loadtxt(str(p)+'_donor.csv',delimiter=',',skiprows=1)
        ac(a[:,0],b[:,0],atol=1e-13,rtol=0)
        ac(a[:,4],b[:,1]+b[:,2],atol=1e-13,rtol=0)
        assert np.all(b[:,1]<0) and np.all(b[:,2]>0)
        if r['run']=='hold72': assert len(b)==91
        ac(simpson(b[:,1:],x=b[:,0],axis=0),[float(r['direct']),float(r['via'])],atol=1e-13,rtol=0)
    print('Checks passed for all tables and refinements. This does not certify continuum errors.')
if __name__=='__main__':main()
