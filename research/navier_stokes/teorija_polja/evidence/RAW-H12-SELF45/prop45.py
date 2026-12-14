"""One-sided rational comparison using the strain projection. All caps use the full residual."""
from cells45 import *
from math import isqrt
from refine44 import subdivide

CP=rt(4*F(22,7)**2/135)
def k45(R):
    return min(shift(R,nu),27*(CP*R)**4/(256*nu**3)+nu)

def certified(start,theta,forcing,squared=False):
    assert abs(theta)<=2
    x=advance(start,theta,forcing)[0]
    return rt(x) if squared else x

def verify_endpoint(start,theta,forcing,x,squared):
    with localcontext() as ctx:
        ctx.prec=85
        exact=transfer(dec(start),dec(theta),dec(forcing))
        if squared:exact=exact.sqrt()
        assert exact<=dec(x)+D('1e-64')

def step(a,b,z,dt):
    # Same velocity comparison as SELF42.
    g=z['g'];th=(g-nu)*dt;src=z['r0']*dt
    end=certified(a,th,src);proof=(a,th,src,False);lam=None
    for L,c in z['dual']:
        theta=2*dt*(g+nu*L)
        if theta>2:continue
        candidate=certified(a*a,theta,2*dt*c,True)
        if candidate<end:
            end=candidate;lam=L;proof=(a*a,theta,2*dt*c,True)
    verify_endpoint(*proof[:3],end,proof[3])
    A=max(a,end)
    def trial(R):
        alpha=z['linear']+k45(R)
        if abs(2*dt*alpha)>2:return None
        p1=(b,dt*alpha,dt*(z['H']*A+z['r1']),False)
        p2=(b*b,2*dt*alpha,2*dt*(z['m']*A*A+z['r1']*R),True)
        y1=certified(*p1);y2=certified(*p2)
        return (y1,'norm',p1) if y1<=y2 else (y2,'square',p2)
    eps=F(1,10**18);probe=up(b+dt*z['r1'])
    for scale in (1001,1010,1030,1050,1080,1125,1150,1200,1250,1300,1400,1500,1750,2000,3000,4000,8000):
        R=up(probe*F(scale,1000)+eps)
        test=trial(R)
        if test is None:return
        if max(b,test[0])<R:break
    else:return
    for _ in range(4):
        r=up(max(b,test[0])+eps)
        if r>=R:break
        other=trial(r)
        if other is None or max(b,other[0])>=r or other[0]>test[0]:break
        test=other;R=r
    x,method,proof=test;par={}
    if A>0:
        for center in (b,(b+max(x,b))/2):
            L=max(1,int((center/A)**2))
            for c,delta in ((CS,0),(CP,1)):
                y=max(F(isqrt(isqrt((L+delta)*10**12)),1000),up(3*c*R/(4*nu)))
                mu=3*c*R/(4*y);rem=nu-mu
                assert rem>=0 and y>0
                alpha=z['linear']+c*R*y**3/4+mu*delta-2*rem*L
                src=(z['m']+rem*L**2)*A**2+z['r1']*R
                if abs(2*dt*alpha)>2:continue
                pr=(b*b,2*dt*alpha,2*dt*src,True)
                bb=certified(*pr)
                if bb<x:
                    x=bb;method='tangent';proof=pr;par=dict(delta=delta,y=y,L=L)
    verify_endpoint(*proof[:3],x,proof[3])
    B=max(x,b)
    assert B<R
    return dict(a=end,A=A,b=x,B=B,R=R,method=method,lam=lam,**par)

def evaluate(rows,projected=True,n=16,from_cell=1,initial=None):
    assert n%16==0 and n>=16
    assert (initial is None)==(from_cell==1)
    if initial is None:a=b=F(0)
    else:a,b=map(F,initial)
    if not projected:old=subdivide(n)
    dt=h/n
    neg=0;worst=first=failed=None;trace=[]
    for j,w in enumerate(rows,from_cell):
        assert j==w['j']
        q=velocity_gradient(lift(w['cell']),'phase')
        q['m']=min(q['m'],F(w['lap']['rate']))
        u=w['rates'];m1,m2,m3,m4=map(F,u['M'])
        for i in range(n):
            t=step(a,b,q,dt) if projected else old(a,b,q)
            if t is None:
                failed=[j,i+1]
                break
            a,b,A,B=t['a'],t['b'],t['A'],t['B']
            K=k45(B) if projected else envelope(B)[0]
            terms=dict(reference=F(u['zmax'][16*i//n]),dual=F(u['dual']),
                       linear=q['linear']*min(rt(m1)*B,2*rt(m2)*A),
                       quadratic=q['linear']*B**2,cross=2*nu*min(rt(m3)*B,rt(m4)*A),
                       self_cost=max(0,K)*B**2)
            hi=up(sum(terms.values()))
            event=dict(cell=j,index=i+1,terms=terms,hi=hi)
            if first is None:
                if hi<0:
                    neg+=1
                    if worst is None or hi>worst['hi']:worst=event
                else:first=event
            trace.append(dict(t,hi=hi))
        if failed:break
    origin=F(from_cell-1)
    return dict(projected=projected,n=n,start=from_cell,trace=trace,negative=origin+F(neg,n),
                through=origin+F(len(trace),n),worst=worst,first=first,failed=failed)
def previous():
    d=load_original('deep')
    o=json.loads((ROOT43/'deep-lap.json.out').read_text())
    return [dict(j=j+1,cell=z,lap=o['cells'][j]['grid'],rates=d['rates'][j]) for j,z in enumerate(d['cells'])]
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    a=evaluate(previous())
    print(float(CP),a['negative'],a['through'],[float(a['trace'][j*16-1]['b']) for j in (20,24,36,43) if len(a['trace'])>=16*j])
    (ROOT45/'pilot.out').write_text(json.dumps(a,default=str))
