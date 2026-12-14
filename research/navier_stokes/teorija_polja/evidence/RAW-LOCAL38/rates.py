"""Instantaneous upper / two-sided bounds and carried-error interval balances on normalized T3."""
from turn import HERE,F,Q,rt,up,prev,q2,sys,json,seed,support,initial
from bounds import inputs,make_row,directional,track,audit,CG,shift,controls,OLD,down,moments,hashlib
from focus import CS,advance
from barrier import barrier
from math import comb

def poly_data(pol,fa,h):
    # Degree-six scalar moments in unit cell time, all coefficients exact.
    D=[0]*7;J=[0]*7
    for i,a in enumerate(pol):
        for j,b in enumerate(pol):
            for q,v in a.items():
                if q in b:
                    value=prev.dot(v,b[q])*q2(q)
                    D[i+j]+=value;J[i+j]+=q2(q)*value
    Z=[F(x,2*Q**2) for x in D]
    J=[F(x,Q**2) for x in J]
    dz=[(k+1)*Z[k+1]/h for k in range(6)]
    V=prev.refbox(pol)
    M=[sum(q2(k)**s*x*x for k,x in V.items()) for s in range(1,5)]
    # Only frequencies overlapping v can contribute to <Av,f>.
    dual=up(sum(q2(k)*x*fa.get(k,0) for k,x in V.items()))
    H2=up(sum(q2(k)*x for k,x in V.items()))
    H3=up(sum(q2(k)*rt(q2(k))*x for k,x in V.items()))
    r2=rt(sum(q2(k)**2*x*x for k,x in fa.items()))
    return dict(Z=Z,J=J,dz=dz,M=M,dual=dual,H2=H2,H3=H3,r2=r2)

def h2_step(start,z,A,B,u,nu,h):
    if start is None:return None
    lin=(1+2*rt(2))*z['g']
    src=(z['H']+2*u['H2'])*B+u['H3']*A+u['r2']
    # Interior comparison for ||A e||. No reset if this additional comparison fails.
    for scale in (F(101,100),F(11,10),F(5,4),F(3,2),F(2),F(3),F(4),F(8)):
        cap=up((start+h*src)*scale+F(1,10**18))
        theta=h*(lin+49*cap**2/nu)
        if theta>2:break
        end,peak=advance(start,theta,h*src)
        if peak<cap:
            assert max(start,end)==peak
            return dict(incoming=start,end=end,peak=peak,cap=cap)
    return None

def interval(co):
    return -prev.scalarbern([-x for x in co]),prev.scalarbern(co)

def slice_poly(p,i,n):
    if n==1:return p
    return [sum(c*comb(j,k)*i**(j-k)/n**j for j,c in enumerate(p) if j>=k) for k in range(len(p))]

def rate(z,B,u,nu,h,d0,n):
    A=z['A'];g=z['g']
    d,j,m3,m4=u['M']
    h2=h2_step(d0,z,A,B,u,nu,h)
    geom=CG*g*(rt(d)*B+B*B)
    cross=2*min(rt(m3)*B,rt(m4)*A)
    cost=u['dual']+geom+nu*cross
    pos=max(0,shift(B,nu))*B**2
    parts=[]
    for i in range(n):
        zl,zu=interval(slice_poly(u['dz'],i,n))
        r=dict(lo=None,hi=up(zu+cost+pos))
        if h2 is not None:
            R=h2['peak']
            err=CS*rt((B*R)**3)
            r['lo']=down(zl-cost-err-nu*R**2)
            r['hi']=min(r['hi'],up(zu+cost+err))
            jl,ju=interval(slice_poly(u['J'],i,n))
            r['diss']=[down(nu*max(0,jl-cross)),up(nu*(ju+cross+R**2))]
            r['prod']=[down(zl+nu*jl-u['dual']-geom-err),up(zu+nu*ju+u['dual']+geom+err)]
            assert r['lo']<=r['hi']
        parts.append(r)
    return h2,parts

def cases(key):
    if key.startswith('Turn'):
        _,n,nt=key.split('-')
        f=seed();nu=F(1,1000);h=F(3,100*int(nt));s=support(f,int(n))
        return dict(id=key,K=2,nu=str(nu)),f,s,h,int(nt)
    case,f,s=inputs(key)
    return case,f,s,1/(128*F(case['nu'])*case['K']**2),128

def sequence(case,field,s,h,nt):
    start=field
    for i in range(nt):
        pol,raw,end=prev.polynomial(start,s,h,F(case['nu']))
        assert pol[0]==start
        fa=prev.resbox(pol,raw,h,F(case['nu']))
        yield pol,fa,end
        start=end

def prepare(key,special=None):
    c,f,s,h,nt=cases(key);nu=F(c['nu'])
    stats=[]
    steps=sequence(c,f,s,h,nt) if special is None else special
    def rows():
        for p,fa,end in steps:
            stats.append(poly_data(p,fa,h))
            if key.startswith('Turn'):
                va=prev.refbox(p)
                z=dict(dt=h,g=up(sum(rt(q2(k))*x/2 for k,x in va.items())),
                       H=up(sum(q2(k)*x for k,x in va.items())),
                       r0=rt(sum(x*x for x in fa.values())),
                       r1=rt(sum(q2(k)*x*x for k,x in fa.items())))
                act=None
            else:z,act=make_row(p,fa,s,c)
            yield z,act,directional(p,z['g'],z['H'])
    if key.startswith('Turn'):
        a=b=F(0);cells=[]
        for z,_,(_,joint,m) in rows():
            g,H=joint
            a,A=advance(a,h*(g-nu),h*z['r0'])
            rec=dict(z,g=g,H=H,m=m,A=A,a_end=a)
            cap,end,B,arg,method=barrier(b,rec,nu)
            assert max(b,end)==B<cap
            cells.append((rec,dict(incoming=b,end=end,peak=B,R=cap,theta=arg,method=method)))
            b=end
        assert len(cells)==nt
    else:
        o=track(c,f,s,rows())
        audit(o)
        blob=json.dumps(o,default=str,sort_keys=True,separators=(',',':'))+'\n'
        r=next(x for x in json.loads((OLD/'ci.json').read_text())['results'] if x['key']==key)
        assert hashlib.sha256(blob.encode()).hexdigest()==r['sha256']
        cells=[(dict(z,**z['geometry']['gram']),t) for z,t in zip(o['cells'],o['routes']['combined']['trace'])]
    return c,f,h,cells,stats

def analyze(key,c,f,h,cells,stats):
    nu=F(c['nu']);nt=len(cells)
    n=10 if key.startswith('Turn') else 1
    d0=F(0);rows=[];parts=[]
    startZ=moments(f)[1]/2
    ends=[[startZ,startZ]]
    for i,((z,t),u) in enumerate(zip(cells,stats)):
        assert t['incoming']==(cells[i-1][1]['end'] if i else 0)
        h2,pieces=rate(z,t['peak'],u,nu,h,d0,n)
        d0=h2['end'] if h2 else None
        parts.extend(pieces)
        m1=sum(u['Z']); j1=sum(u['J'])
        linear=min(rt(j1)*z['a_end'],rt(2*m1)*t['end'])
        ends.append([down(m1-linear),up(m1+linear+t['end']**2/2)])
        rows.append(dict(step=i+1,H2=h2,Z=ends[-1],steps=pieces))
    assert len(rows)==len(cells)
    inc=[i for i,r in enumerate(parts) if r['lo'] is not None and r['lo']>0]
    dec=[i for i,r in enumerate(parts) if r['hi']<0]
    unknown=sorted(set(range(nt*n))-set(inc)-set(dec))
    def runs(ids):
        ranges=[]
        for i in ids:
            if not ranges or ranges[-1][1]!=i:ranges.append([i,i+1])
            else:ranges[-1][1]+=1
        return ranges
    hz=h/n
    summary=dict(key=key,count=nt,step=str(h),slices=n,
                 increasing=runs(inc),decreasing=runs(dec),unknown=runs(unknown),
                 h2=sum(r['H2'] is not None for r in rows),
                 worst_upper=str(max(p['hi'] for p in parts)))
    if key.startswith('Turn'):
        summary['initial']=initial()
        summary['last']=parts[-1]
    result=dict(scope='T3 conditional smooth solution. Ranges index time boundaries, unit h/slices.',
                summary=summary,rows=rows)
    blob=json.dumps(result,sort_keys=True,default=str,separators=(',',':'))+'\n'
    (HERE/(key+'.json')).write_text(blob)
    print('RATE_RESULT',json.dumps({k:v for k,v in summary.items() if k not in ('initial','last')}|
              {'sha256':hashlib.sha256(blob.encode()).hexdigest()},default=str),flush=True)
    return result

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    controls()
    key=sys.argv[1]
    analyze(key,*prepare(key))
