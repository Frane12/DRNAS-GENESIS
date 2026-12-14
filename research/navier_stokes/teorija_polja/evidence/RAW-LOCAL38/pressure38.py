"""Pressure excess bound and high precision audit of the derivative comparisons."""
from curvature import C
from rates import (HERE,sys,json,F,rt,up,down,CG,prev,q2,cases,sequence,poly_data,directional,barrier,advance)
from audit import localcontext,D,dec,transfer

def prove(key,steps=None):
    case,f,s,h,nt=cases(key);nu=F(case['nu'])
    data=json.loads((HERE/('curve-'+key+'.json')).read_text())
    rows=data['trace']
    if steps is None:steps=sequence(case,f,s,h,nt)
    out=[];a=b=d=r=F(0)
    with localcontext() as ctx:
        ctx.prec=85;tol=D('1e-64')
        for i,(pol,fa,end) in enumerate(steps):
            z=rows[i]
            box=prev.refbox(pol)
            V=[up(sum(rt(q2(k)**p)*x for k,x in box.items())) for p in range(5)]
            u=poly_data(pol,fa,h)
            _,(g,H),m=directional(pol,V[1]/2,V[2])
            r0=rt(sum(x*x for x in fa.values()))
            r1=rt(sum(q2(k)*x*x for k,x in fa.items()))
            r3=rt(sum(q2(k)**3*x*x for k,x in fa.items()))
            an,A=advance(a,h*(g-nu),h*r0)
            assert transfer(dec(a),dec(h*(g-nu)),dec(h*r0))<=dec(an)+tol
            a=an
            bn,B,cap=map(F,z['H1'])
            assert max(bn,b)==B<cap
            # Verify the better of two exact scalar solutions, including the square-to-norm step.
            xx=max(D(1),(D(3)*D(6)*dec(cap)/(D(4)*D(7)*dec(nu)))**2)
            theta=dec(h)*(D(2)*dec(g)/D(3).sqrt()+D(6)/7*dec(cap)*xx*xx.sqrt()-dec(nu)*xx**2)
            y1=transfer(dec(b),theta,dec(h*(H*A+r1)))
            y2=transfer(dec(b*b),2*theta,dec(2*h*(m*A*A+r1*cap))).sqrt()
            assert min(y1,y2)<=dec(bn)+tol
            b=bn
            for name in ('H2','H3'):
                old,nxt,peak,cap=map(F,(z[name][k] for k in ('incoming','end','peak','cap')))
                assert max(old,nxt)==peak<cap
                if name=='H2':
                    assert d==old
                    theta=dec(h)*((1+2*D(2).sqrt())*dec(g)+dec(49*cap**2/nu))
                    src=(H+2*V[2])*B+V[3]*A+u['r2']
                    d=nxt;L=peak
                else:
                    assert r==old
                    theta=dec(h*(4*g+13*C*cap))
                    src=6*V[2]*L+4*V[3]*B+V[4]*A+r3
                    r=nxt;R=peak
                assert transfer(dec(old),theta,dec(h*src))<=dec(nxt)+tol
            U=V[1]/2+C*R
            visc=up(CG*nu*U*(rt(u['M'][0])+B)*(rt(u['M'][2])+R))
            pressure=down(-F(z['Pdot'][1])-visc)
            assert pressure>0
            out.append(dict(step=i+1,viscous_abs=visc,excess_lower=pressure))
            if len(out)==len(rows):break
    assert len(out)==len(rows)
    summary=dict(through=h*len(out),min_excess=min(p['excess_lower'] for p in out),
                 max_viscous=max(p['viscous_abs'] for p in out),count=len(out))
    print('PRESSURE_RESULT',key,json.dumps(summary,default=str),flush=True)
    (HERE/('pressure-'+key+'.json')).write_text(json.dumps(dict(summary=summary,rows=out),default=str,indent=2)+'\n')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    prove(sys.argv[1])
