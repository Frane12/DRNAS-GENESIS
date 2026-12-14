"""Refine a unique root under the strictly negative second derivative from curvature.py."""
from rates import (HERE,sys,json,F,rt,up,down,CG,CS,prev,q2,cases,sequence,poly_data,directional,barrier,h2_step,advance,controls,initial)
from curvature import C
def bisect(key,steps=None):
    data=json.loads((HERE/'curve-Turn-192-60.json').read_text())
    curvature=F(data['summary']['max_Zddot'])
    assert curvature<0 and F(data['summary']['through'])==F(9,500)
    case,f,s,h,nt=cases(key)
    assert key.startswith('Turn-')
    nu=F(case['nu'])
    if steps is None:steps=sequence(case,f,s,h,nt)
    a=b=d=F(0)
    left=F(0);right=F(9,500);pos=neg=None
    for i,(pol,fa,end) in enumerate(steps):
        va=prev.refbox(pol)
        _,(g,H),m=directional(pol,up(sum(rt(q2(k))*x/2 for k,x in va.items())),up(sum(q2(k)*x for k,x in va.items())))
        u=poly_data(pol,fa,h)
        r0=rt(sum(x*x for x in fa.values()))
        r1=rt(sum(q2(k)*x*x for k,x in fa.items()))
        a,A=advance(a,h*(g-nu),h*r0)
        z=dict(A=A,H=H,m=m,g=g,r1=r1,dt=h)
        cap,b,B,theta,method=barrier(b,z,nu)
        drow=h2_step(d,z,A,B,u,nu,h)
        d=drow['end'];L=drow['peak']
        v,_,m3,m4=u['M']
        error=u['dual']+CG*g*(rt(v)*B+B*B)+CS*rt((B*L)**3)
        cost=error+2*nu*min(rt(m3)*B,rt(m4)*A)
        def test(t):
            s=t/h-i
            assert 0<=s<=1
            r=sum(x*s**j for j,x in enumerate(u['dz']))
            return down(r-cost-nu*L**2),up(r+cost)
        for side in ('left','right'):
            lo=i*h;hi=(i+1)*h
            for _ in range(26):
                t=(lo+hi)/2
                l,r=test(t)
                if side=='left':
                    if l>0:
                        lo=t
                        if t>left:left=t;pos=l
                    else:hi=t
                else:
                    if r<0:
                        hi=t
                        if t<right:right=t;neg=r
                    else:lo=t
        if (i+1)*h>=F(9,500):break
    assert 0<left<right<F(9,500) and pos>0>neg
    dmin=F(data['summary']['min_dissdot']);dmax=F(data['summary']['max_abs_dissdot'])
    assert dmin>0
    fraction=[down(1-right*dmax/initial()['Zdot']),up(1-left*dmin/initial()['Zdot'])]
    result=dict(key=key,left=left,right=right,left_Zdot_min=pos,right_Zdot_max=neg,
                production_fraction=fraction)
    print('BRACKET_RESULT',json.dumps(result,default=str),float(left),float(right),flush=True)
    (HERE/('bracket-'+key+'.json')).write_text(json.dumps(result,default=str,indent=2)+'\n')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    controls()
    bisect(sys.argv[1])
