"""One fixed-window comparison, with no reset. Outputs exact rational endpoints and local signs."""
from panel import *
from rates import slice_poly,interval
from bounds import physical,poly_stats,end_stats
from focus import CS

def advance_one(a,b,z,n):
    dt=h/n
    g,H,m,r0,r1=(z[k] for k in ('g','H','m','r0','r1'))
    end,A=advance(a,(g-nu)*dt,r0*dt)
    test=barrier(b,dict(z,A=A,dt=dt),nu)
    if test is None:return
    R,b1,B,theta,method=test
    assert max(b,b1)==B<R and max(a,end)==A
    with localcontext() as ctx:
        ctx.prec=85
        w,v,r,t=map(dec,(g,nu,R,dt));tol=D('1e-64')
        aa=transfer(dec(a),t*(w-v),t*dec(r0))
        assert aa<=dec(end)+tol
        x=max(D(1),(D(3)*dec(CS)*r/(D(4)*v))**2)
        arg=t*(D(2)*w/D(3).sqrt()+dec(CS)*r*x*x.sqrt()-v*x*x)
        if method=='square':
            bb=transfer(dec(b)**2,2*arg,2*t*(dec(m)*dec(A)**2+dec(r1)*r)).sqrt()
        else:bb=transfer(dec(b),arg,t*(dec(H)*dec(A)+dec(r1)))
        assert bb<=dec(b1)+tol
    return dict(a=end,b=b1,A=A,B=B,R=R,method=method)

def run(label,source):
    out={};cells=[];stats=[];state={}
    for n in (1,16):
        out[n]=dict(trace=[],failed=None,negative=0)
        state[n]=(F(0),F(0))
    start=field
    for j,(pol,fa) in enumerate(source):
        assert pol[0]==start
        v={}
        for d in pol:prev.addraw(v,d)
        start={q:x for q,x in v.items() if any(x)}
        prev.field_check(start)
        g,H,m=geom(pol)
        z=dict(g=g,H=H,m=m,r0=rt(sum(x*x for x in fa.values())),
               r1=rt(sum(q2(k)*x*x for k,x in fa.items())),outputs=len(fa))
        cells.append(z)
        u=poly_data(pol,fa,h)
        stats.append((poly_stats(pol),end_stats(start)))
        for n in list(state):
            a,b=state[n];row=out[n]
            for i in range(n):
                t=advance_one(a,b,z,n)
                if t is None:
                    row['failed']=[j+1,i+1]
                    del state[n];break
                B=t['B'];A=t['A']
                d,_,m3,m4=u['M']
                err=u['dual']+CG*g*(rt(d)*B+B*B)+2*nu*min(rt(m3)*B,rt(m4)*A)
                hi=up(interval(slice_poly(u['dz'],i,n))[1]+err+max(0,shift(B,nu))*B**2)
                if n==1:assert rate(dict(z,A=A),B,u,nu,h,None,1)[1][0]['hi']==hi
                if row['negative']==j*n+i and hi<0:row['negative']+=1
                t['hi']=hi;row['trace'].append(t)
                a,b=t['a'],t['b']
                state[n]=(a,b)
        if not state:break
    for n,row in out.items():
        t=row['trace'];count=len(t)
        row.update(through=F(count,n),time=h*F(count,n),negative_time=h*F(row['negative'],n),
                   b12=t[12*n-1]['b'] if count>=12*n else None)
        coarse=[];trace=[]
        for j in range(count//n):
            piece=t[j*n:(j+1)*n];z=cells[j]
            coarse.append(dict(z,dt=h,geometry=dict(gram=dict(g=z['g'],H=z['H'],A=max(x['A'] for x in piece),a_end=piece[-1]['a']))))
            trace.append(dict(end=piece[-1]['b'],peak=max(x['B'] for x in piece)))
        row['physical']=physical(dict(case=case,cells=coarse,routes=dict(combined=dict(trace=trace))),stats)
    return dict(key=label,case=case,h=h,cells=cells,paths=out,support=sorted(get(label)))

def finish(label,out):
    obj=json.dumps(out,default=str,sort_keys=True,separators=(',',':'))+'\n'
    (HERE/(label+'.json')).write_text(obj)
    table={n:{k:r[k] for k in ('through','time','negative_time','b12','failed')} for n,r in out['paths'].items()}
    print('H12_RESULT',json.dumps(dict(key=label,paths=table,sha256=hashlib.sha256(obj.encode()).hexdigest()),default=str),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    controls();prev.controls(case)
    if '--fast' in sys.argv:
        import fast
        fast.enable()
    label=sys.argv[1]
    finish(label,run(label,series(get(label),29)))
