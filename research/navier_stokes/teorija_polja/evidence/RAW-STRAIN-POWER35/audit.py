"""Secondary scalar audit for STRAIN-POWER35. Does not enclose the PDE on its own."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import json
from pathlib import Path
import sys

def dec(x):
    a=F(x)
    return D(a.numerator)/D(a.denominator)

def transfer(start,theta,forcing):
    exponential=theta.exp()
    return start*exponential+forcing*((exponential-1)/theta if theta else 1)

def check(case,data,old,Av,result):
    # Compare against an independently evaluated exact exponential solution
    # at high precision, instead of reusing the trapezoidal exponential bound.
    with localcontext() as ctx:
        ctx.prec=85
        tol=D('1e-64')
        nu=dec(case['nu']);K=D(case['K'])
        a=b=D(0)
        delta=[D(0),D(0)]
        c=D(15)/16
        assert len(result['trace'])==result['completed_cells']
        assert result['certified']==(len(result['trace'])==len(data))
        for i,row in enumerate(result['trace']):
            z=data[i]
            dt,g,H,A,r0,r1=(dec(z[k]) for k in ('dt','g','H','A','r0','r1'))
            olda=a
            a=transfer(a,(g-nu)*dt,dt*r0)
            assert max(a,olda)<=A+tol
            R=dec(row['cap'])
            start,end,top=map(dec,(row['incoming'],row['end'],row['local']))
            assert start==b and max(start,end)<=top<R
            x=max(D(1),(D(3)*D(6)*R/(D(4)*D(7)*nu))**2)
            penalty=D(6)/7*R*x*x.sqrt()-nu*x*x
            arg=dt*(D(2)/D(3).sqrt()*g+penalty)
            b_exact=transfer(b,arg,dt*(H*A+r1))
            assert b_exact<=end+tol
            b=end
            for j,(bu,vu) in enumerate(z['amps']):
                factor=D(1 if j else 4)
                eu=min(A,factor.sqrt()*top/K)
                ha=min(c.sqrt()*eu,max(c/4,factor/16).sqrt()*top/K)
                change=min(c*(dec(bu)*eu+eu**2/2),dec(vu)*ha+ha**2/2)
                delta[j]=max(delta[j],change)
        if result['certified']:
            for j in range(2):
                score=dec(Av[j])+2*delta[j]/dec(old[j]['B0'])
                assert score<=dec(result['S'][j])+tol
                assert (dec(result['S'][j])<D(29)/250)==result['passed'][j]
        return len(result['trace'])

if __name__=='__main__':
    if not __debug__ or len(sys.argv)<2: raise SystemExit('Pass one or more power_H*.json files with assertions enabled.')
    for path in sys.argv[1:]:
        data=json.loads(Path(path).read_text())
        cmp=data['comparison']
        print(path,check(data['case'],data['cells'],cmp['donors'],cmp['Av'],cmp['routes']['joint']))
