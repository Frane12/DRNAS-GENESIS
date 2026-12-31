"""Regression checks on the archived full-prefix data and on the analytic exponents."""
from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
from analyze import read,analyze,phases
from evolve import cases

# Interpolated powers of (Z,B,U) for the discarded outer slot.
def test_exponents():
    g=np.array([F(5,16),F(3,16),F(0)])
    w=np.array([F(5,32),F(11,32),F(0)])
    gh=np.array([F(0),F(1,2),F(-5,4)])
    wh=np.array([F(0),F(1,2),F(-5,8)])
    assert list(4*g+F(4,5)*(gh-g))==[1,1,-1]
    for error in [F(2,5)*(gh-g),F(4,5)*(wh-w)]:
        assert list(g+2*w+error)==[F(1,2),1,F(-1,2)]
    assert F(3,10)*4+F(4,5)==2 and F(7,20)*4+F(3,5)==2

def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:compare(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):compare(x,y)
    else:np.testing.assert_allclose(a,b,rtol=1e-7,atol=1e-10)

def check():
    test_exponents()
    ref=json.loads(Path('summary.json').read_text())
    for tag in cases:
        r=analyze(tag)
        for suffix in (['0.0005','0.0002','5e-05'] if tag in ('half','C') else ['0.0005']):
            r[suffix]=phases(tag,suffix)
            p=json.loads(Path(tag+'_'+suffix+'.json').read_text())
            assert max(p['neutral'])<1e-10 and len(p['renewals'])>0
        compare(r,ref[tag])
        for j,row in enumerate(r['blocks']):
            c=row['cuts'][1+(j==2)]
            assert abs(c['ibp_error'])<1e-6 and abs(c['S']-1)<.0002
            assert c['theta'][0]>0>row['cuts'][3]['theta'][0]
        z=read(tag+'_zones')
        assert abs(z['pressA']+z['pressB']).max()<1e-11
        for label in 'AB':
            err=z['adv'+label]+z['press'+label]+z['visc'+label]-z['rate'+label]
            assert abs(err).max()<1e-10
        if tag in ('C','half'):
            q=read(tag+'_coverage')
            p=read(tag+'_5e-05')
            err=np.trapezoid(q['missing05'],x=q['t'])
            den=np.trapezoid(p['amp3'],x=p['t'])+err
            assert p['normI3'][0]/den>.88
            assert r['5e-05'][3]['P']/den>.85
            print(tag,'phase lower estimates',p['normI3'][0]/den,r['5e-05'][3]['P']/den)
    assert read('C_defect')['full'].max()<.00052
    assert read('half_defect')['centered'].max()<.26*read('B_defect')['centered'].max()
    print('PASS: archived numerical checks and rational exponent identities')
if __name__=='__main__':check()
