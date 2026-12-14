"""Rigorous obstruction to one-radius comparisons and diagnostic time subdivisions."""
from adapt import (F,CG,barrier,advance,inputs,reference,json,HERE,sys,
                   localcontext,D,dec,transfer)
from focus import CS
from math import factorial
from hashlib import sha256

def obstruction(B,g,nu,dt):
    # For B above transition and R>B, the homogeneous part alone requires
    # B exp(alpha+c R^4)<R. Thus 4c B^4 exp(1+4alpha) must be <1.
    assert 3*CS*B>=4*nu and g>=0
    alpha=CG*g*dt
    c=dt*27*CS**4/(256*nu**3)
    x=1+4*alpha
    lo=4*c*B**4*sum(x**j/factorial(j) for j in range(19))
    lower=F((10**10*lo).__floor__(),10**10)
    assert lower>1
    return str(lower)

def solve(c,rows,n,first_split):
    nu=F(c['nu']);a=b=F(0);count=F(0);digest=sha256()
    for j,(z,_,(_,joint,m)) in enumerate(rows):
        g,H=joint
        parts=n if j>=first_split else 1
        dt=z['dt']/parts
        for i in range(parts):
            an,A=advance(a,(g-nu)*dt,z['r0']*dt)
            attempt=barrier(b,dict(z,g=g,H=H,A=A,m=m,dt=dt),nu)
            if attempt is None:
                result=dict(through=str(count),time=str(count*z['dt']),failed_cell=j+1,part=i+1,
                            incoming_b=str(b),sha256=digest.hexdigest())
                if parts==1:result['no_radius_lower']=obstruction(b,g,nu,dt)
                return result
            R,end,peak,theta,method=attempt
            assert max(b,end)==peak<R
            with localcontext() as ctx:
                ctx.prec=85
                h=dec(dt);v=dec(nu);r=dec(R);w=dec(g)
                t=transfer(dec(a),h*(w-v),h*dec(z['r0']))
                assert max(t,dec(a))<=dec(A)+D('1e-64') and t<=dec(an)+D('1e-64')
                x=max(D(1),(D(3)*D(6)*r/(D(4)*D(7)*v))**2)
                arg=h*(D(2)*w/D(3).sqrt()+D(6)/7*r*x*x.sqrt()-v*x*x)
                if method=='square':
                    pred=transfer(dec(b)**2,2*arg,2*h*(dec(m)*dec(A)**2+dec(z['r1'])*r)).sqrt()
                else:pred=transfer(dec(b),arg,h*(dec(H)*dec(A)+dec(z['r1'])))
                assert pred<=dec(end)+D('1e-64')
            digest.update(('|'.join(map(str,(j,i,parts,an,A,b,R,end,method)))+'\n').encode())
            a,b=an,end
            count+=F(1,parts)
    raise RuntimeError('Extend the input rows')

def diagnose(key,gen):
    c=inputs(key)[0]
    rows=list(gen)
    base=solve(c,rows,1,0);at=base['failed_cell']-1
    result=dict(key=key,original=base,whole={},late={})
    for n in (2,4,8,16):
        for label,cut in [('whole',0),('late',at)]:
            v=solve(c,rows,n,cut)
            result[label][str(n)]=v
            print(key,label,n,v['through'],v['time'],flush=True)
    return result

def run(key):
    from itertools import islice
    case,field,s=inputs(key)
    gen=reference(case,field,s)
    result=diagnose(key,islice(gen,{'H12-138':12,'H12-240':14,'H12-320':16}[key]))
    (HERE/(key+'-steps.json')).write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    run(sys.argv[1])
