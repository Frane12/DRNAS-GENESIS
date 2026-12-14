"""Third derivative error control and a signed upper bound on Z'' near the Turn zero."""
from rates import (HERE,sys,json,F,up,down,rt,Q,q2,prev,cases,sequence,poly_data,interval,
                   CG,directional,barrier,h2_step,advance,controls,hashlib,initial)
from math import comb
C=F(7,2)
def differentiated(p,h):
    return [(i+1)*v/h for i,v in enumerate(p[1:])]

def h3_step(start,g,src,h):
    for scale in [F(101,100),F(11,10),F(5,4),F(3,2),F(2),F(4),F(8)]:
        cap=up((start+h*src)*scale+F(1,10**18))
        theta=h*(4*g+13*C*cap)
        if theta>2:break
        end,peak=advance(start,theta,h*src)
        if max(start,end)==peak<cap:
            return dict(incoming=start,end=end,peak=peak,cap=cap)
    raise RuntimeError('No verified H3 comparison radius')

def compute(key,steps=None):
    assert key.startswith('Turn-')
    case,f,s,h,nt=cases(key);nu=F(case['nu'])
    # Need strict concavity only until the known negative-rate region.
    upto=18*nt//30
    if steps is None:steps=sequence(case,f,s,h,nt)
    a=b=d=r=F(0);trace=[]
    for i,(pol,fa,end) in enumerate(steps):
        va=prev.refbox(pol)
        V=[up(sum(rt(q2(k)**p)*x for k,x in va.items())) for p in range(5)]
        u=poly_data(pol,fa,h)
        D,J,M3,_=u['M']
        _,(g,H),m=directional(pol,V[1]/2,V[2])
        r0=rt(sum(x*x for x in fa.values()))
        r1=rt(sum(q2(k)*x*x for k,x in fa.items()))
        r3=rt(sum(q2(k)**3*x*x for k,x in fa.items()))
        a,A=advance(a,h*(g-nu),h*r0)
        z=dict(A=A,H=H,m=m,g=g,r1=r1,dt=h)
        cap,b,B,theta,method=barrier(b,z,nu)
        drow=h2_step(d,z,A,B,u,nu,h)
        d=drow['end'];L=drow['peak']
        src=6*V[2]*L+4*V[3]*B+V[4]*A+r3
        rrow=h3_step(r,g,src,h)
        r=rrow['end'];R=rrow['peak']
        # Compute time derivative coefficient boxes independently of the residual.
        poly_t=[{q:tuple((j+1)*x for x in v) for q,v in p.items()} for j,p in enumerate(pol[1:])]+[{}]
        vt={k:x/h for k,x in prev.refbox(poly_t).items()}
        gt=up(sum(rt(q2(k))*x/2 for k,x in vt.items()))
        Bt=rt(sum(q2(k)*x*x for k,x in vt.items()))
        Y=up(nu*R+r1+2*V[1]*B+V[0]*L+V[2]*A+4*C*L**2)
        # Markov on [0,1] applied to <Av,f>, degree <=9.
        dualprime=162*u['dual']/h
        pErr=up((CG*g*rt(D)+4*g*B+2*B*C*R*rt(F(1,6)))*Y+
                  4*g*B*Bt+CG*gt*B**2+dualprime)
        jErr=up(2*nu*((rt(M3)+R)*Y+R*Bt))
        Z2=differentiated(u['dz'],h)
        DJ=differentiated(u['J'],h)
        pl,pu=interval([nu*x+(Z2[j] if j<len(Z2) else 0) for j,x in enumerate(DJ)])
        jl,ju=interval([nu*x for x in DJ])
        zl,zu=interval(Z2)
        trace.append(dict(step=i+1,H3=rrow,H2=drow,H1=[b,B,cap],gradient_time_error=Y,
                          Pdot=[down(pl-pErr),up(pu+pErr)],dissdot=[down(jl-jErr),up(ju+jErr)],
                          Zddot=[down(zl-pErr-jErr),up(zu+pErr+jErr)]))
        if i+1==upto:break
    assert len(trace)==upto
    summary=dict(key=key,count=upto,through=upto*h,
                 max_Zddot=max(x['Zddot'][1] for x in trace),max_Pdot=max(x['Pdot'][1] for x in trace),
                 min_dissdot=min(x['dissdot'][0] for x in trace),max_abs_dissdot=max(abs(y) for x in trace for y in x['dissdot']))
    blob=json.dumps(dict(summary=summary,trace=trace),default=str,sort_keys=True,separators=(',',':'))+'\n'
    (HERE/('curve-'+key+'.json')).write_text(blob)
    print('CURVE_RESULT',json.dumps(summary|dict(sha256=hashlib.sha256(blob.encode()).hexdigest()),default=str),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    controls()
    compute(sys.argv[1])
