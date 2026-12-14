"""H12. Dual residual in velocity and tangent dissipation in the gradient comparison."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'RAW-H12-WINDOW39'))
from window import *
from check28 import sexp
from math import isqrt
from collections import defaultdict

def support(label):
    if label!='weight1920':return get(label)
    s=set(map(tuple,json.loads((ROOT/'more.json').read_text())))
    assert len(s)==1920 and get('weight960')<=s and all(prev.neg(q) in s and q2(q)>0 for q in s)
    return s

def rebuild(rows):
    s=get('weight960');wt={};vals=[]
    for p,fa in rows:
        g,H,m=geom(p)
        r1=rt(sum(q2(k)*x*x for k,x in fa.items()))
        vals.append((fa,sexp(CG*g*h),r1))
    assert len(vals)==16
    w=F(1)
    for fa,E,r in reversed(vals):
        for k,x in fa.items():
            if k in s or k<prev.neg(k):continue
            v=q2(k)*x*x
            wt[k]=wt.get(k,0)+up(w*v/r)
        w=up(w*E)
    assert prev.enrich(s,wt,480)==support('weight1920')
    print('1920 MODES REBUILT',flush=True)

def dual(fa):
    shell=defaultdict(int)
    for k,x in fa.items():
        v=x*Q
        assert v.denominator==1
        shell[q2(k)]+=v.numerator**2
    # Round up each shell on a common fine grid before summation.
    scale=10**30
    values=[]
    for L in (0,32,64,128,256,512,1024,2048,4096,8192):
        u=sum(-(-(v*scale)//(k+L)) for k,v in shell.items())
        values.append((L,up(F(u,scale*Q**2)/(4*nu))))
    return values

def guarded(a,b,z,n,mode):
    if mode=='old':return advance_one(a,b,z,n)
    g,H,m,r0,r1=(z[k] for k in ('g','H','m','r0','r1'))
    dt=h/n
    end,A=advance(a,(g-nu)*dt,r0*dt)
    lam=None;cost=F(0)
    if mode in ('dual','both'):
        for L,c in z['dual']:
            theta=2*dt*(g+nu*L)
            if theta>2:continue
            candidate=rt(advance(a*a,theta,2*dt*c)[0])
            if candidate<end:
                end=candidate;lam=L;cost=c
        A=max(a,end)
    test=barrier(b,dict(z,A=A,dt=dt),nu)
    if test is None:return
    R,b1,B,theta,method=test
    par=None
    if mode in ('tan','both') and A>0:
        # Keep the already valid R. Tangent at x=y^2 for x=||Ae||/||grad e||.
        # Integer L approximates the incoming gradient/velocity ratio squared.
        for center in (b,(b+B)/2):
            L=max(1,int((center/A)**2))
            y=max(F(isqrt(isqrt(L*10**12)),1000),up(3*CS*R/(4*nu)))
            rem=nu-3*CS*R/(4*y)
            assert rem>=0 and y>0
            alpha=CG*g+CS*R*y**3/4-2*rem*L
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
        arg=t*(D(2)*w/D(3).sqrt()+dec(CS)*r*x*x.sqrt()-v*x*x)
        if method=='tangent':
            L,y=par;y=dec(y)
            rem=v-D(3)*dec(CS)*r/(4*y)
            arg=t*(2*w/D(3).sqrt()+dec(CS)*r*y**3/4-2*rem*L)
            bb=transfer(dec(b)**2,2*arg,2*t*((dec(m)+rem*L**2)*dec(A)**2+dec(r1)*r)).sqrt()
        elif method=='square':
            bb=transfer(dec(b)**2,2*arg,2*t*(dec(m)*dec(A)**2+dec(r1)*r)).sqrt()
        else:bb=transfer(dec(b),arg,t*(dec(H)*dec(A)+dec(r1)))
        assert bb<=dec(b1)+tol
    return dict(a=end,b=b1,A=A,B=B,R=R,method=method,lam=lam,tangent=par)

def compare(label,source):
    out={};cells=[];stats=[];state={}
    for mode,n in [('old',1),('old',16),('dual',16),('tan',16),('both',1),('both',16)]:
        key=mode+str(n)
        out[key]=dict(mode=mode,n=n,trace=[],failed=None,negative=0)
        state[key]=(F(0),F(0))
    start=field
    for j,(pol,fa) in enumerate(source):
        assert pol[0]==start
        v={}
        for d in pol:prev.addraw(v,d)
        start={q:x for q,x in v.items() if any(x)}
        prev.field_check(start)
        g,H,m=geom(pol)
        z=dict(g=g,H=H,m=m,r0=rt(sum(x*x for x in fa.values())),
               r1=rt(sum(q2(k)*x*x for k,x in fa.items())),outputs=len(fa),dual=dual(fa))
        cells.append(z)
        u=poly_data(pol,fa,h)
        stats.append((poly_stats(pol),end_stats(start)))
        for key in list(state):
            a,b=state[key];row=out[key];n=row['n']
            for i in range(n):
                t=guarded(a,b,z,n,row['mode'])
                if t is None:
                    row['failed']=[j+1,i+1]
                    del state[key];break
                B=t['B'];A=t['A']
                d,_,m3,m4=u['M']
                err=u['dual']+CG*g*(rt(d)*B+B*B)+2*nu*min(rt(m3)*B,rt(m4)*A)
                hi=up(interval(slice_poly(u['dz'],i,n))[1]+err+max(0,shift(B,nu))*B**2)
                if n==1:assert rate(dict(z,A=A),B,u,nu,h,None,1)[1][0]['hi']==hi
                if row['negative']==j*n+i and hi<0:row['negative']+=1
                t['hi']=hi;row['trace'].append(t)
                a,b=t['a'],t['b']
                state[key]=(a,b)
        if not state:break
    for key,row in out.items():
        n=row['n'];t=row['trace'];count=len(t)
        row.update(through=F(count,n),time=h*F(count,n),negative_time=h*F(row['negative'],n),
                   b12=t[12*n-1]['b'] if count>=12*n else None)
        coarse=[];trace=[]
        for j in range(count//n):
            piece=t[j*n:(j+1)*n];z=cells[j]
            coarse.append(dict(z,dt=h,geometry=dict(gram=dict(g=z['g'],H=z['H'],A=max(x['A'] for x in piece),a_end=piece[-1]['a']))))
            trace.append(dict(end=piece[-1]['b'],peak=max(x['B'] for x in piece)))
        row['physical']=physical(dict(case=case,cells=coarse,routes=dict(combined=dict(trace=trace))),stats)
    return dict(key=label,case=case,h=h,cells=cells,paths=out,support=sorted(support(label)))

def write(label,out):
    obj=json.dumps(out,default=str,sort_keys=True,separators=(',',':'))+'\n'
    (ROOT/(label+'.json')).write_text(obj)
    table={n:[r[k] for k in ('through','negative_time')] for n,r in out['paths'].items()}
    print('DISSIPATION_RESULT',json.dumps(dict(key=label,paths=table,sha256=hashlib.sha256(obj.encode()).hexdigest()),default=str),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    controls();prev.controls(case)
    if '--fast' in sys.argv:
        import fast
        fast.enable()
    label=sys.argv[1]
    if label=='rebuild':rebuild(series(get('weight960'),16))
    else:write(label,compare(label,series(support(label),33)))
