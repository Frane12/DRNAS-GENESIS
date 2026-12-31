"""Exact algebra and archived numerical controls. No PDE proof by sampling."""
from pathlib import Path
import json
import io
import csv
import sys
import numpy as np
from scipy.integrate import simpson
import sympy as sp
from pressure_check import SHA

def symbolic():
    h,H,t,r,x,a,z,v = sp.symbols("h H t r x a z v",positive=True)
    # Product of the two L^2 normalized causal majorants at coincident starts.
    def k(T,early):
        return (t/T)**(-sp.Rational(1,4) if early else -1)/sp.sqrt(T)
    overlap=sum(sp.integrate(k(h,p)*k(H,q),(t,l,u)) for p,q,l,u in [
        (True,True,0,h),(False,True,h,H),(False,False,H,sp.oo)])
    assert sp.simplify(overlap-6*(h/H)**sp.Rational(1,4)+3*sp.sqrt(h/H))==0
    assert sp.simplify(z/(2*v)*(h**2-(h-2*x)**2)-2*z/v*x*(h-x))==0
    y=sp.symbols('y',real=True)
    # Passive shear profile, exact PDE residual and fast enstrophy.
    w=a*sp.sin(x-a*t*sp.sin(y))
    assert sp.simplify(sp.diff(w,t)+a*sp.sin(y)*sp.diff(w,x))==0
    phase=sp.symbols('phase',real=True)
    g=sum(sp.diff(w,d)**2 for d in (x,y))+a*a*sp.cos(y)**2
    g=g.subs(sp.cos(x-a*t*sp.sin(y))**2,sp.cos(phase)**2)
    assert sp.simplify(sp.integrate(g,(phase,0,2*sp.pi),(y,0,2*sp.pi))/(2*sp.pi)**2
                       -a**2-a**4*t**2/4)==0

def viscous_shear():
    from fractions import Fraction as Q
    T,m,delta = 4096,256,Q(1,10**14)
    d = Q(1,2)+Q(T*T,4)
    e = delta*(T+T*T+Q(T**3,3))
    num = d-e*(1+T+T*T)
    assert num>0 and 2**(2*19)<m**5
    ratio = Q(m*m,m*m+1)*num**2/d
    total = 2*delta*T/(m*m*(m*m+1))
    assert ratio>4186550>2**20 and total<Q(2,10**20)
    print('Exact rational checks: Z ratio lower',float(ratio),'sum bound',float(total))

def check(path):
    out=io.StringIO()
    table=csv.writer(out,lineterminator='\n')
    table.writerow(['run','test','value','reference','status'])
    def test(name,key,value,goal,passes):
        table.writerow([name,key,value,goal,'PASS' if passes else 'FAIL'])
    for name in SHA:
        doc=json.loads((path/(name+'.json')).read_text())
        rows=doc['rows']
        assert doc['sha']==SHA[name] and len(rows)==15
        t=np.array([r['t'] for r in rows])
        assert t[0]==0 and np.all(np.diff(t)>0)
        assert len({r['sha'] for r in rows})==len(rows)
        assert max(abs(r['err_B']) for r in rows)<1e-8
        assert max(abs(r['pressure_Z']) for r in rows)<1e-8
        for rule,fn in [('trapezoid',np.trapezoid),('simpson',simpson)]:
            x=doc[rule]
            for k,val in x.items():
                direct = fn([r[k] for r in rows],x=t)/rows[0]['Z']
                np.testing.assert_allclose(direct,val,atol=1e-13,rtol=0)
                if name!='N320-primary':
                    v=abs(val-primary[rule][k])
                    test(name,rule+'_'+k+'_vs_primary',v,'<=1e-4',v<=1e-4)
            test(name,rule+'_difference2',x['difference2'],'abs<1e-4',abs(x['difference2'])<1e-4)
            test(name,rule+'_difference4',x['difference4'],'>0.9',x['difference4']>.9)
        for k in ('Q2','Q4'):
            v=np.sign(doc['simpson'][k])*np.sign(doc['trapezoid'][k])
            test(name,k+'_same_sign',v,'+1',v==1)
        if name=='N320-primary':
            primary=doc
            saved=Path('../spatial_zone_replay/high_self_n320_sampled.json')
            if saved.exists():
                old=json.loads(saved.read_text())
                assert old['fieldSHA']==[r['sha'] for r in rows]
                np.testing.assert_allclose(t,old['times'],atol=1e-14,rtol=0)
                for label,stored in [('trapezoid','trap'),('simpson','simpson')]:
                    x=doc[label]
                    z=old[stored]
                    np.testing.assert_allclose([x['Q2'],x['Q4'],x['Y']],
                        [z[0][0],z[1][0],z[0][-1]],atol=1e-12,rtol=0)
    return out.getvalue()

if __name__=='__main__':
    symbolic()
    viscous_shear()
    path = Path(sys.argv[1]) if len(sys.argv)>1 and not sys.argv[1].startswith('--') else Path('.')
    text=check(path)
    if '--write' in sys.argv:
        (path/'controls.csv').write_text(text)
    elif (path/'controls.csv').exists():
        assert (path/'controls.csv').read_text()==text
    print('Exact checks passed. Preserved numerical failures:')
    print('\n'.join(line for line in text.splitlines() if 'FAIL' in line))
