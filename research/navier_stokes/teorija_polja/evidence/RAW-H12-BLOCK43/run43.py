"""One fixed initial condition and four actual recalculations, including all output modes."""
from select43 import *
from phase import estimate

def record(pol,fa,s):
    g,H,m=geom(pol)
    phase=estimate(pol)
    r0=r1=outside=0
    for k,v in fa.items():
        w=v*Q;assert w.denominator==1
        e=w.numerator**2;r0+=e;r1+=q2(k)*e
        if k not in s:outside+=q2(k)*e
    z=dict(g=g,H=H,m=m,r0=rt(F(r0,Q**2)),r1=rt(F(r1,Q**2)),outputs=len(fa),dual=dual(fa),
           phase=phase,outside2=up(F(outside,Q**2)))
    return z,poly_data(pol,fa,h)

def records(key,stream):
    at,s=modes(key);start=field
    for j,(pol,fa) in enumerate(stream):
        active=BASIS if j<at else s
        assert pol[0]==start and all(set(p)<=active for p in pol)
        v={}
        for d in pol:prev.addraw(v,d)
        start={q:x for q,x in v.items() if any(x)}
        prev.field_check(start)
        z,u=record(pol,fa,active)
        yield z,u,(poly_stats(pol),end_stats(start))

def run(key,rows):
    n=16;cells=[];stats=[];rates=[];trace=[];neg=0;failed=None
    at,s=modes(key)
    for j,(z,u,st) in enumerate(rows):
        cells.append(z);stats.append(st)
        d,_,m3,m4=u['M']
        costs=[interval(slice_poly(u['dz'],i,n))[1] for i in range(n)]
        rates.append(dict(zmax=costs,M=u['M'],dual=u['dual']))
        q=velocity_gradient(z,'phase')
        for i in range(n):
            a,b=(trace[-1]['a'],trace[-1]['b']) if trace else (F(0),F(0))
            t=step42(a,b,q)
            if t is None:
                failed=[j+1,i+1];break
            B=t['B'];A=t['A']
            err=u['dual']+q['linear']*(rt(d)*B+B*B)+2*nu*min(rt(m3)*B,rt(m4)*A)
            hi=up(costs[i]+err+max(0,envelope(B)[0])*B**2)
            if neg==j*n+i and hi<0:neg+=1
            t['hi']=hi;trace.append(t)
        if (j+1)%4==0 or failed is not None:
            print('CELL',key,j+1,'r1',float(z['r1']),'parts',len(trace),'b',float(trace[-1]['b']),flush=True)
        if failed is not None:break
    count=len(trace)
    path=dict(trace=trace,negative=neg,failed=failed,through=F(count,n),negative_time=F(neg,n)*h,time=F(count,n)*h)
    coarse=[];tt=[]
    for j in range(count//n):
        piece=trace[j*n:(j+1)*n];z=cells[j]
        coarse.append(dict(z,dt=h,geometry=dict(gram=dict(g=z['g'],H=z['H'],A=max(x['A'] for x in piece),a_end=piece[-1]['a']))))
        tt.append(dict(end=piece[-1]['b'],peak=max(x['B'] for x in piece)))
    path['physical']=physical(dict(case=case,cells=coarse,routes=dict(combined=dict(trace=tt))),stats)
    out=dict(key=key,case=case,h=h,cells=cells,rates=rates,paths={'phase':path},support=sorted(s),switch=at,constants=C)
    out['slope']=sharper(out,42,'phase')
    return out

def emit(out):
    key=out['key']
    path=out['paths']['phase']
    blob=json.dumps(out,default=str,sort_keys=True,separators=(',',':'))+'\n'
    (ROOT43/(key+'.json.out')).write_text(blob)
    info=dict(key=key,sha256=hashlib.sha256(blob.encode()).hexdigest(),through=path['through'],negative=out['slope']['negative_cells'],
              time=out['slope']['time'],failed=path['failed'],b24=path['trace'][383]['b'])
    print('BLOCK_RESULT',json.dumps(info,default=str),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    controls();prev.controls(case)
    if '--fast' in sys.argv:
        import fast
        fast.enable()
    key=sys.argv[1]
    emit(run(key,records(key,trajectory(key))))
