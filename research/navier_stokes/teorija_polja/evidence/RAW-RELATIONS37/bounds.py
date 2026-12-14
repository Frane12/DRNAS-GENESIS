"""A posteriori bounds for physical observables, conditional on STRAIN-ADAPT36.
The v polynomials generate exact time moments. The error need not be band limited.
"""
from pathlib import Path
import sys,json,hashlib
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'RAW-STRAIN-ADAPT36'
sys.path.insert(0,str(OLD))
from adapt import inputs,prev,make_row,directional,track,audit,CG,F,up,rt,q2
from focus import Q,shift,controls

def down(x):return -up(-x)

def moments(v):
    # L2 norms squared with weights 1,s,s^2.
    return tuple(F(sum(prev.dot(u,u)*q2(k)**p for k,u in v.items()),Q**2) for p in (0,1,2))

def poly_stats(pol):
    # Cell-mean D and J from the exact cubic, then pointwise moment majorants.
    den=420
    acc=[0,0]
    for i,a in enumerate(pol):
        for j,b in enumerate(pol):
            for k,x in a.items():
                if k not in b:continue
                s=q2(k)
                h=(den//(1+i+j))*s*prev.dot(x,b[k])
                acc[0]+=h;acc[1]+=s*h
    d,j=(F(v,den*Q**2) for v in acc)
    box=prev.refbox(pol)
    weights=[(q2(k),x*x) for k,x in box.items()]
    M=[F(0)]+[sum(s**i*y for s,y in weights) for i in range(1,5)]
    assert 0<=d<=M[1] and 0<=j<=M[2]
    return d,j,M

def end_stats(end):
    m,d,j=moments(end)
    inv=up(sum(F(prev.dot(x,x),q2(k)*Q**2) for k,x in end.items()))
    return m,d,j,inv

def ref(case,field,support,stats):
    start=field
    nu=F(case['nu']);dt=1/(128*nu*case['K']**2)
    for i in range(128):
        pol,raw,end=prev.polynomial(start,support,dt,nu)
        assert pol[0]==start
        fa=prev.resbox(pol,raw,dt,nu)
        z,actions=make_row(pol,fa,support,case)
        stats.append((poly_stats(pol),end_stats(end)))
        yield z,actions,directional(pol,z['g'],z['H'])
        start=end

def shifted(lam,m,d,j,inv,a,b):
    # <(A-lambda)v,e> and bounds on (||grad e||^2-lambda||e||^2)/2.
    c=min(rt(j-2*lam*d+lam**2*m)*a,rt(d-2*lam*m+lam**2*inv)*b)
    mid=(d-lam*m)/2
    return mid-c-max(0,lam-1)*a*a/2,mid+c+b*b/2

def physical(o,stats):
    case=o['case'];K=case['K'];nu=F(case['nu'])
    u=prev.initial_general(case)
    m0,d0,_=moments(u);rho0=d0/m0
    lambdas=sorted(set([rho0]+[F(i*K*K,8) for i in range(25)]))
    shares=[F(i,8) for i in range(1,8)]
    budgets={s:F(0) for s in shares}
    lower={l:F(0) for l in lambdas};upper=dict(lower)
    rows=[]
    for i,t in enumerate(o['routes']['combined']['trace']):
        z=o['cells'][i];h=z['dt'];geom=z['geometry']['gram']
        a,b=geom['a_end'],t['end']
        A,B=geom['A'],t['peak']
        g,H,mx=geom['g'],geom['H'],z['m']
        (D,J,M),(m,d,j,inv)=stats[i]
        assert B>=b and A>=a and m>0 and d>0
        # A fixed share of viscosity is integrated over the entire prefix.
        for s in shares:
            loss=shift(B,nu*(1-s))
            rhs=max(0,CG*g+loss)*B**2+min(H*A*B,mx*A**2)+z['r1']*B
            budgets[s]+=up(h*rhs)
        cost,share=min((v/s,s) for s,v in budgets.items())
        e0=max(F(0),m/2-rt(m)*a+a*a/2) if a*a<m else F(0)
        e1=min(m0/2,m/2+rt(m)*a+a*a/2)
        assert 0<e0<=e1
        z0,z1=shifted(0,m,d,j,inv,a,b)
        assert z0>0 and z1>=z0
        r0,r1=z0/e1,z1/e0
        lo=[];hi=[]
        for lam in lambdas:
            # Squared moment bounds are sums of s^p(s-lambda)^2 V_k^2.
            c2=M[4]-2*lam*M[3]+lam**2*M[2]
            c1=M[3]-2*lam*M[2]+lam**2*M[1]
            cross=2*min(rt(c2)*A,rt(c1)*B)
            neg=min(lam**2*A*A/4,max(0,lam-1)*B*B)
            lower[lam]+=down(nu*h*(J-lam*D-cross-neg))
            upper[lam]+=up(nu*h*(J-lam*D+cross))
            w0,w1=shifted(lam,m,d,j,inv,a,b)
            r0=max(r0,lam+w0/(e1 if w0>=0 else e0))
            r1=min(r1,lam+w1/(e0 if w1>=0 else e1))
            w_init=(d0-lam*m0)/2
            lo.append((w0-w_init+lower[lam],lam))
            # Remove b^2/2 here, it is covered by the same integrated error budget.
            hi.append((w1-b*b/2-w_init+upper[lam]+cost,lam))
        pl,ll=max(lo);ph,lh=min(hi)
        assert pl<=ph and 0<r0<=r1 and ll>=0 and lh>=0
        rows.append(dict(step=i+1,time=h*(i+1),E=[down(e0),up(e1)],Z=[down(z0),up(z1)],
                         rho=[down(r0),up(r1)],P_integral=[down(pl),up(ph)],
                         unshifted_lower=down(lo[0][0]),lambda_lower=ll,lambda_upper=lh,
                         share=share,integrated_error_budget=up(cost)))
    return dict(E0=m0/2,Z0=d0/2,rho0=rho0,rows=rows)

def emit(key,o,stats):
    audit(o)
    vals=physical(o,stats)
    rows=vals['rows']
    assert len(rows)==o['routes']['combined']['completed']
    both=[r['step'] for r in rows if r['P_integral'][0]>0 and r['Z'][1]<vals['Z0'] and r['rho'][1]<vals['rho0']]
    output=dict(key=key,scope='Conditional periodic NS comparison, evaluated endpoints only',simultaneous=both,**vals)
    blob=json.dumps(output,default=str,sort_keys=True,indent=2)+'\n'
    (HERE/(key+'.json')).write_text(blob)
    short=[{k:([float(v) for v in r[k]] if isinstance(r[k],list) else float(r[k])) for k in ('step','Z','rho','P_integral','unshifted_lower')} for r in rows if r['step'] in (12,len(rows))]
    print('PHYSICAL_RESULT',json.dumps(dict(key=key,rows=len(rows),both=len(both),samples=short,
                    sha256=hashlib.sha256(blob.encode()).hexdigest())),flush=True)

def main(key):
    case,field,s=inputs(key)
    controls();prev.controls(case)
    stats=[]
    o=track(case,field,s,ref(case,field,s,stats))
    blob=json.dumps(o,default=str,sort_keys=True,separators=(',',':'))+'\n'
    row=next(x for x in json.loads((OLD/'ci.json').read_text())['results'] if x['key']==key)
    assert hashlib.sha256(blob.encode()).hexdigest()==row['sha256']
    emit(key,o,stats)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    main(sys.argv[1])
