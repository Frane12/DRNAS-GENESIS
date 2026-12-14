"""H12: test two 1920-mode supports with identical time mesh, velocity and gradient transports."""
from choose import HERE41,chosen
from phase import estimate
from dissipate import *
import dissipate

def step(a,b,z):
    g,H,m,r0,r1=(z[k] for k in ('g','H','m','r0','r1'))
    n=16;dt=h/n
    end,A=advance(a,(g-nu)*dt,r0*dt)
    lam=None;cost=F(0)
    for L,c in z['dual']:
        theta=2*dt*(g+nu*L)
        if theta>2:continue
        candidate=rt(advance(a*a,theta,2*dt*c)[0])
        if candidate<end:
            end=candidate;lam=L;cost=c
    A=max(a,end)
    # barrier() uses CG*g for the gradient. Keep the two rates distinct.
    gg=z['linear']
    test=barrier(b,dict(z,A=A,dt=dt,g=gg/CG),nu)
    if test is None:return
    R,b1,B,theta,method=test
    par=None
    if A>0:
        for center in (b,(b+B)/2):
            L=max(1,int((center/A)**2))
            y=max(F(isqrt(isqrt(L*10**12)),1000),up(3*CS*R/(4*nu)))
            rem=nu-3*CS*R/(4*y)
            assert rem>=0 and y>0
            alpha=gg+CS*R*y**3/4-2*rem*L
            src=(m+rem*L**2)*A**2+r1*R
            if abs(2*dt*alpha)>2:continue
            bb=rt(advance(b*b,2*dt*alpha,2*dt*src)[0])
            if bb<b1:
                b1=bb;B=max(b,b1);par=(L,y);method='tangent'
    assert max(a,end)==A and max(b,b1)==B<R
    with localcontext() as ctx:
        ctx.prec=85
        w,v,r,t=map(dec,(g,nu,R,dt));tol=D('1e-64')
        if lam is None:aa=transfer(dec(a),t*(w-v),t*dec(r0))
        else:aa=transfer(dec(a)**2,2*t*(w+v*lam),2*t*dec(cost)).sqrt()
        assert aa<=dec(end)+tol
        x=max(D(1),(D(3)*dec(CS)*r/(D(4)*v))**2)
        arg=t*(dec(gg)+dec(CS)*r*x*x.sqrt()-v*x*x)
        if method=='tangent':
            L,y=par;y=dec(y)
            rem=v-D(3)*dec(CS)*r/(4*y)
            arg=t*(dec(gg)+dec(CS)*r*y**3/4-2*rem*L)
            bb=transfer(dec(b)**2,2*arg,2*t*((dec(m)+rem*L**2)*dec(A)**2+dec(r1)*r)).sqrt()
        elif method=='square':
            bb=transfer(dec(b)**2,2*arg,2*t*(dec(m)*dec(A)**2+dec(r1)*r)).sqrt()
        else:bb=transfer(dec(b),arg,t*(dec(H)*dec(A)+dec(r1)))
        assert bb<=dec(b1)+tol
    return dict(a=end,b=b1,A=A,B=B,R=R,method=method,lam=lam,tangent=par)

def velocity_gradient(z,mode):
    g=z['g'];c=z['phase']['rate']
    if mode=='gram':return dict(z,linear=CG*g)
    if mode=='phase':return dict(z,g=min(g,c),linear=min(CG*g,c))
    raise ValueError(mode)

def data(key,rows,provider=None):
    s=chosen(key);start=field
    for j,(pol,fa) in enumerate(rows):
        assert pol[0]==start
        v={}
        for d in pol:prev.addraw(v,d)
        start={q:x for q,x in v.items() if any(x)}
        prev.field_check(start)
        g,H,m=geom(pol)
        phase=estimate(pol) if provider is None else provider(j,pol)
        z=dict(g=g,H=H,m=m,r0=rt(sum(x*x for x in fa.values())),
               r1=rt(sum(q2(k)*x*x for k,x in fa.items())),outputs=len(fa),dual=dual(fa),
               phase=phase,outside2=up(sum(q2(k)*x*x for k,x in fa.items() if k not in s)))
        u=poly_data(pol,fa,h)
        st=poly_stats(pol),end_stats(start)
        yield z,u,st

def measure(key,data):
    paths={k:dict(trace=[],failed=None,negative=0) for k in ('gram','phase')}
    n=16;stats=[];cells=[];rates=[]
    for j,(z,u,st) in enumerate(data):
        cells.append(z);stats.append(st)
        d,_,m3,m4=u['M']
        costs=[interval(slice_poly(u['dz'],i,n))[1] for i in range(n)]
        rates.append(dict(zmax=costs,M=u['M'],dual=u['dual']))
        for mode,path in paths.items():
            if path['failed']:continue
            q=velocity_gradient(z,mode);trace=path['trace']
            for i in range(n):
                a,b=(trace[-1]['a'],trace[-1]['b']) if trace else (F(0),F(0))
                t=step(a,b,q)
                if t is None:
                    path['failed']=[j+1,i+1];break
                B=t['B'];A=t['A']
                err=u['dual']+q['linear']*(rt(d)*B+B*B)+2*nu*min(rt(m3)*B,rt(m4)*A)
                hi=up(costs[i]+err+max(0,shift(B,nu))*B**2)
                if path['negative']==j*n+i and hi<0:path['negative']+=1
                t['hi']=hi;trace.append(t)
        if all(r['failed'] for r in paths.values()):break
    for mode,path in paths.items():
        trace=path['trace'];count=len(trace)
        path.update(through=F(count,n),negative_time=F(path['negative'],n)*h,time=F(count,n)*h)
        coarse=[];tt=[]
        for j in range(count//n):
            piece=trace[j*n:(j+1)*n];z=cells[j]
            # Keep the older, valid g for the integrated error budget in RELATIONS37.
            coarse.append(dict(z,dt=h,geometry=dict(gram=dict(g=z['g'],H=z['H'],A=max(x['A'] for x in piece),a_end=piece[-1]['a']))))
            tt.append(dict(end=piece[-1]['b'],peak=max(x['B'] for x in piece)))
        path['physical']=physical(dict(case=case,cells=coarse,routes=dict(combined=dict(trace=tt))),stats)
    return dict(key=key,case=case,h=h,cells=cells,rates=rates,paths=paths,support=sorted(chosen(key)))

def emit41(obj):
    key=obj['key'];blob=json.dumps(obj,default=str,sort_keys=True,separators=(',',':'))+'\n'
    (HERE41/(key+'.json.out')).write_text(blob)
    short={k:[r['through'],r['negative_time'],r['trace'][383]['b'],r['failed']] for k,r in obj['paths'].items()}
    print('TRANSFER_RESULT',json.dumps(dict(key=key,paths=short,sha256=hashlib.sha256(blob.encode()).hexdigest()),default=str),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    controls();prev.controls(case)
    if '--fast' in sys.argv:
        import fast
        fast.enable()
    key=sys.argv[1]
    emit41(measure(key,data(key,series(chosen(key),44))))
