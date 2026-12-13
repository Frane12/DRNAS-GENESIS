"""Full periodic NSE rational residual propagation, no cut in residual.
Rebuild sparse cubic polynomial every step; coefficient pruning enters residual and restart error.
Uses sibling FULL27 / PROP25 / INTERVAL23. All inequalities are rational.
"""
from pathlib import Path
import sys,json,argparse
HERE=Path(__file__).resolve().parent
for folder in ('CORE-GAMMA-FULL27','DRNAS_GAMMA_FULL27'):
    sys.path.insert(0,str(HERE.parent/folder))
import full27 as a
m=a.m; Q=a.Q

def prune(v,degree,h,tol):
    keep={k:w for k,w in v.items() if sum(map(abs,w))*h**degree>=tol}
    return m.round_field(keep)

def poly(v,nu,h,tol):
    p=[v]
    for n in range(3):
        c=m.add(m.visc(p[n],nu),*(a.full(p[i],p[n-i]) for i in range(n+1)))
        p.append(prune(m.scale(c,Q(1,n+1)),n+1,h,tol))
    return p

def residual(p,nu):
    out=[]
    for n in range(7):
        r=m.add(m.scale(p[n+1],n+1) if n<3 else {},m.scale(m.visc(p[n],nu),-1) if n<4 else {},*(m.scale(a.full(p[i],p[n-i]),-1) for i in range(4) if 0<=n-i<4))
        out.append(a.norm(r,1))
    return out

def expupper(x):
    assert 0<=x<16
    return (1-x/16)**(-16)

def check(p,R,t,h,e0,U,nu,r0,A0,speed):
    rmin=r0-speed*(t+h); assert rmin>0
    P=a.polyval([a.norm(v) for v in p],h); P1=a.polyval([a.norm(v,1) for v in p],h)
    grad=a.polyval([a.moment(v,1) for v in p],h); hess=a.polyval([a.moment(v,2) for v in p],h)
    G=A0/rmin+grad+hess
    local=sum(x*h**(i+1)/Q(i+1) for i,x in enumerate(R))
    e=m.up(expupper(G*h)*(e0+local))
    B=a.ep(p,m.V);F=a.ep(p,m.W)
    Bmin=B[0]-sum(abs(v)*h**i for i,v in enumerate(B) if i); Bmax=P*P/2
    db=(U+P)*e/2; b=Bmin-db
    assert b>0
    qerr=db/b; gradU=P1+e; Nu=A0*gradU
    Np=a.polyval([a.moment(v,0) for v in p],h)*P1
    rateP=(P*Np+nu*P1*P1)/Bmin
    rateerr=(e*Nu+P*(A0+grad)*e+qerr*U*Nu+nu*((gradU+P1)*e+qerr*gradU**2)+rateP*db)/b
    patherr=P*a.polyval(R,h)/Bmin
    H=[x-y for x,y in zip(a.polyprod(a.diff(F),B),a.polyprod(F,a.diff(B)))]
    Hlow=H[0]+sum(min(Q(0),v)*h**i for i,v in enumerate(H) if i)
    Hhigh=H[0]+sum(max(Q(0),v)*h**i for i,v in enumerate(H) if i)
    lower=(Hlow/(Bmax**2) if Hlow>=0 else Hlow/(Bmin**2))-patherr-rateerr
    upper=(Hhigh/(Bmin**2) if Hhigh>=0 else Hhigh/(Bmax**2))+patherr+rateerr
    # First window: separate intercept and slope, retaining vanishing errors.
    if e0==0 and H[0]>0:
        C1=m.up(expupper(G*h)*sum(x*h**i/Q(i+1) for i,x in enumerate(R)))
        db1=(U+P)*C1/2; qerr1=db1/b
        rateerr1=(C1*Nu+P*(A0+grad)*C1+qerr1*U*Nu+nu*((gradU+P1)*C1+qerr1*gradU**2)+rateP*db1)/b
        path0=P*R[0]/Bmin
        path1=P*a.polyval(R[1:],h)/Bmin
        Hslope=H[1]-sum(abs(x)*h**(i-1) for i,x in enumerate(H) if i>=2)
        if Hslope>0:
            intercept=H[0]/Bmax**2-path0; slope=Hslope/Bmax**2-rateerr1-path1
            lower=max(lower,intercept+min(Q(0),slope)*h)
        else:intercept=slope=None
    else:intercept=slope=None
    qend=a.polyval(F,h)/a.polyval(B,h)
    return dict(t=t,h=h,rmin=rmin,G=G,R=R,integrated_residual=local,initial_error=e0,window_error=e,q_lower_rate=lower,q_upper_rate=upper,q_end=qend,q_end_error=qerr,Bmin=b,reference_support=[len(v) for v in p],path_rate_error=patherr,state_rate_error=rateerr,first_intercept=intercept,first_slope=slope)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--steps',type=int,default=5);parser.add_argument('--h',default='1/1000');parser.add_argument('--tol',default='1/10000000000');args=parser.parse_args()
    u=m.initial24();nu=Q(307194167423129,40651259904000000);U=a.norm(u);h=Q(args.h);tol=Q(args.tol)
    r0=Q(1,2)
    A0=m.up(sum(a.norm({k:v})*expupper(r0*sum(map(abs,k))) for k,v in u.items()))
    speed=A0+1
    print('A0',float(A0),'analytic lifespan',float(r0/speed),flush=True)
    records=[]; e=Q(0);v=u;t=Q(0)
    for i in range(args.steps):
        if r0-speed*(t+h)<=r0/4:break
        p=poly(v,nu,h,tol);R=residual(p,nu)
        rec=check(p,R,t,h,e,U,nu,r0,A0,speed)
        endpoint=m.add(*(m.scale(z,h**j) for j,z in enumerate(p)))
        vnew=prune(endpoint,0,h,tol); jump=a.norm(m.add(vnew,m.scale(endpoint,-1)),1)
        e=m.up(rec['window_error']+jump); rec.update(restart_jump=jump,carried_error=e,restart_support=len(vnew))
        records.append(rec); t+=h;v=vnew
        print(i+1,'t',float(t),'modes',rec['reference_support'],'r',float(rec['rmin']),'E',float(e),'qdot lower',float(rec['q_lower_rate']), 'res',float(rec['integrated_residual']),flush=True)
        (HERE/'cont28_results.json').write_text(json.dumps(m.encode(dict(scope='exact rational full periodic NSE reference/residual; continuous growth only on strictly positive lower-rate windows; same TURN24 initial datum; no R3 or global claim',nu=nu,r0=r0,A0=A0,speed=speed,tol=tol,records=records)),indent=2))
if __name__=='__main__':main()
