"""Localized scalar Hausdorff-Young bound for the strain of an unrestricted error."""
from transfer import *
from math import isqrt

def constant(tau):
    if tau==0:return CS
    assert tau in (1,2,4,8,16)
    pi=F(22,7)
    ratio=((1-F(1,4*tau))/(1-F(1,2*tau)*(1-4/(3*pi))))**3
    return rt(pi**2*ratio**2/32)
C={j:constant(j) for j in (0,1,2,4,8,16)}
def envelope(R):
    return min([(shift(R,nu),0)]+[(27*(c*R)**4/(256*nu**3)+3*nu*j*j,j) for j,c in C.items() if j])
def trial(b,z,A,R):
    dt=h/16
    k,j=envelope(R)
    alpha=z['linear']+k
    if dt*alpha>2:return
    yn=advance(b,dt*alpha,dt*(z['H']*A+z['r1']))[0]
    ys=rt(advance(b*b,2*dt*alpha,2*dt*(z['m']*A*A+z['r1']*R))[0])
    x=min(yn,ys)
    return dict(R=R,b=x,B=max(x,b),method='norm' if yn<=ys else 'square',tau=j)

def step42(a,b,z):
    dt=h/16
    g=z['g'];end=advance(a,(g-nu)*dt,z['r0']*dt)[0];lam=None;cost=F(0)
    for L,c in z['dual']:
        theta=2*dt*(g+nu*L)
        if theta>2:continue
        candidate=rt(advance(a*a,theta,2*dt*c)[0])
        if candidate<end:end=candidate;lam=L;cost=c
    A=max(a,end)
    eps=F(1,10**18);probe=up(b+dt*z['r1'])
    best=None
    for scale in (1001,1010,1030,1050,1080,1125,1150,1200,1250,1300,1400,1500,1750,2000,3000,4000,8000):
        R=up(probe*F(scale,1000)+eps)
        test=trial(b,z,A,R)
        if test is None:break
        if test['B']<R:best=test;break
    if best is None:return
    for _ in range(4):
        R=up(best['B']+eps)
        if R>=best['R']:break
        test=trial(b,z,A,R)
        if test['B']>=R or test['b']>best['b']:break
        best=test
    R=best['R']
    # Preserve the already certified cap for the tangent improvements.
    if A>0:
        for center in (b,(b+best['B'])/2):
            L=max(1,int((center/A)**2))
            for j in (0,2,4,8):
                c=C[j];delta=3*j*j
                y=max(F(isqrt(isqrt((L+delta)*10**12)),1000),up(3*c*R/(4*nu)))
                mu=3*c*R/(4*y);rem=nu-mu
                assert rem>=0 and y>0
                alpha=z['linear']+c*R*y**3/4+mu*delta-2*rem*L
                src=(z['m']+rem*L**2)*A**2+z['r1']*R
                if abs(2*dt*alpha)>2:continue
                bb=rt(advance(b*b,2*dt*alpha,2*dt*src)[0])
                if bb<best['b']:
                    best=dict(R=R,b=bb,B=max(b,bb),method='tangent',tau=j,L=L,y=y)
    assert max(a,end)==A and max(b,best['b'])==best['B']<R
    with localcontext() as ctx:
        ctx.prec=85;tol=D('1e-64')
        w,v,r,t=map(dec,(g,nu,R,dt))
        if lam is None:aa=transfer(dec(a),t*(w-v),t*dec(z['r0']))
        else:aa=transfer(dec(a)**2,2*t*(w+v*lam),2*t*dec(cost)).sqrt()
        assert aa<=dec(end)+tol
        j=best['tau'];c=dec(C[j]);delta=D(3*j*j)
        x=(3*c*r/(4*v))**2
        if not j:x=max(D(1),x)
        arg=t*(dec(z['linear'])+c*r*x*x.sqrt()-v*x*x+v*delta)
        if best['method']=='tangent':
            L=best['L'];y=dec(best['y'])
            mu=3*c*r/(4*y);rem=v-mu
            arg=t*(dec(z['linear'])+c*r*y**3/4+mu*delta-2*rem*L)
            bb=transfer(dec(b)**2,2*arg,2*t*((dec(z['m'])+rem*L**2)*dec(A)**2+dec(z['r1'])*r)).sqrt()
        elif best['method']=='square':
            bb=transfer(dec(b)**2,2*arg,2*t*(dec(z['m'])*dec(A)**2+dec(z['r1'])*r)).sqrt()
        else:bb=transfer(dec(b),arg,t*(dec(z['H'])*dec(A)+dec(z['r1'])))
        assert bb<=dec(best['b'])+tol
    return dict(best,a=end,A=A,lam=lam)

def evaluate(key,rows):
    n=16;cells=[];stats=[];rates=[];paths={}
    for name in ('gram','phase'):paths[name]=dict(trace=[],negative=0,failed=None)
    for j,(z,u,st) in enumerate(rows):
        cells.append(z);stats.append(st)
        d,_,m3,m4=u['M']
        costs=[interval(slice_poly(u['dz'],i,n))[1] for i in range(n)]
        rates.append(dict(zmax=costs,M=u['M'],dual=u['dual']))
        for name,path in paths.items():
            if path['failed']:continue
            q=velocity_gradient(z,name);trace=path['trace']
            for i in range(n):
                a,b=(trace[-1]['a'],trace[-1]['b']) if trace else (F(0),F(0))
                t=step42(a,b,q)
                if t is None:
                    path['failed']=[j+1,i+1];break
                B=t['B'];A=t['A']
                err=u['dual']+q['linear']*(rt(d)*B+B*B)+2*nu*min(rt(m3)*B,rt(m4)*A)
                hi=up(costs[i]+err+max(0,envelope(B)[0])*B**2)
                if path['negative']==j*n+i and hi<0:path['negative']+=1
                t['hi']=hi;trace.append(t)
        if all(r['failed'] for r in paths.values()):break
    for name,path in paths.items():
        trace=path['trace'];count=len(trace)
        path.update(through=F(count,n),negative_time=F(path['negative'],n)*h,time=F(count,n)*h)
        coarse=[];tt=[]
        for j in range(count//n):
            piece=trace[j*n:(j+1)*n];z=cells[j]
            coarse.append(dict(z,dt=h,geometry=dict(gram=dict(g=z['g'],H=z['H'],A=max(x['A'] for x in piece),a_end=piece[-1]['a']))))
            tt.append(dict(end=piece[-1]['b'],peak=max(x['B'] for x in piece)))
        path['physical']=physical(dict(case=case,cells=coarse,routes=dict(combined=dict(trace=tt))),stats)
    return dict(key=key,case=case,h=h,cells=cells,rates=rates,paths=paths,support=sorted(chosen(key)),constants=C)

def emit42(obj):
    key=obj['key'];blob=json.dumps(obj,default=str,sort_keys=True,separators=(',',':'))+'\n'
    (HERE41/(key+'-self.json.out')).write_text(blob)
    short={k:[r['through'],r['negative_time'],r['trace'][383]['b'],r['failed']] for k,r in obj['paths'].items()}
    print('SELF_RESULT',json.dumps(dict(key=key,paths=short,sha256=hashlib.sha256(blob.encode()).hexdigest()),default=str),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    controls();prev.controls(case)
    if '--fast' in sys.argv:
        import fast
        fast.enable()
    key=sys.argv[1]
    emit42(evaluate(key,data(key,series(chosen(key),44))))
