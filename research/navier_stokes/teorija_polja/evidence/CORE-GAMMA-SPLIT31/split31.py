"""SPLIT31: exact rational two-norm full periodic NSE error enclosure.
All residual modes retained. Rebuild APOST30 references and verify all prior residual norms.
"""
from pathlib import Path
import sys,json,argparse,hashlib,time
HERE=Path(__file__).resolve().parent
for folder in ('CORE-GAMMA-APOST30','DRNAS_GAMMA_APOST30'):
    sys.path.insert(0,str(HERE.parent/folder))
import apost30 as p30
c=p30.c;a=p30.a;m=p30.m;Q=p30.Q
ARCHIVE_SHA='0b967d4e60e566f227e812b763a6005cb833daddf453babdce13153a97b010d7'
def gradnorm(v):
    return p30.sqrt_up(sum(m.dot(k,k)*m.dot(z,z) for k,z in v.items()))
def residuals(p,nu):
    out=[]
    for n in range(7):
        x=m.add(m.scale(p[n+1],n+1) if n<3 else {},m.scale(m.visc(p[n],nu),-1) if n<4 else {},*(m.scale(a.full(p[i],p[n-i]),-1) for i in range(4) if 0<=n-i<4))
        out.append((a.norm(x),gradnorm(x),a.norm(x,1),len(x)))
    return out

def evaluate(p,R,h,x0,y0,U,nu,cap):
    s,H,gp,_=p30.geometry(p,h); A=max(s-nu,0); D=max(2*s-nu/2+Q(27*13**4,32)/nu**3*cap**4,0)
    if max(A,D)*h>=16:return None
    fa=c.expupper(A*h); fd=c.expupper(D*h)
    R0,R1,RH,counts=map(list,zip(*R))
    I0=sum(z*h**(i+1)/Q(i+1) for i,z in enumerate(R0)); I1=sum(z*h**(i+1)/Q(i+1) for i,z in enumerate(R1))
    Ix=fa*(x0*h+sum(z*h**(i+2)/Q((i+1)*(i+2)) for i,z in enumerate(R0)))
    x=m.up(fa*(x0+I0)); y=m.up(fd*(y0+I1+H*Ix))
    if y>=cap:return None
    P=a.polyval([a.norm(z) for z in p],h); Pgrad=a.polyval([gradnorm(z) for z in p],h)
    B=a.ep(p,m.V);F=a.ep(p,m.W)
    Bmin=B[0]-sum(abs(v)*h**i for i,v in enumerate(B) if i);Bmax=P*P/2
    db=(U+P)*x/2;b=Bmin-db
    if b<=0:return None
    gradU=Pgrad+y; C_D=p30.dc();rateP=(gp*P*P+nu*Pgrad*Pgrad)/Bmin
    def er(x1,y1):
        db1=(U+P)*x1/2; q1=db1/b
        nerr=(gp*(U+P)+C_D*U*U)*x1
        verr=nu*((gradU+Pgrad)*y1+q1*gradU**2)
        return (nerr+verr+rateP*db1)/b
    rateerr=er(x,y);patherr=P*a.polyval(R0,h)/Bmin
    HP=[v-w for v,w in zip(a.polyprod(a.diff(F),B),a.polyprod(F,a.diff(B)))]
    Hlow=HP[0]+sum(min(Q(0),v)*h**i for i,v in enumerate(HP) if i)
    Hhigh=HP[0]+sum(max(Q(0),v)*h**i for i,v in enumerate(HP) if i)
    lower=Hlow/(Bmax**2 if Hlow>=0 else Bmin**2)-patherr-rateerr
    upper=Hhigh/(Bmin**2 if Hhigh>=0 else Bmax**2)+patherr+rateerr
    intercept=slope=None
    if x0==0 and y0==0 and HP[0]>0:
        cx=fa*sum(z*h**i/Q(i+1) for i,z in enumerate(R0))
        cy=fd*(sum(z*h**i/Q(i+1) for i,z in enumerate(R1))+H*cx*h/2)
        hs=HP[1]-sum(abs(z)*h**(i-1) for i,z in enumerate(HP) if i>=2)
        if hs>0:
            intercept=HP[0]/Bmax**2-P*R0[0]/Bmin
            slope=hs/Bmax**2-er(cx,cy)-P*a.polyval(R0[1:],h)/Bmin
            lower=max(lower,intercept+min(Q(0),slope)*h)
    return dict(h=h,s=s,H=H,A=A,D=D,residual_l2=R0,residual_grad=R1,residual_h1=RH,residual_modes=counts,local_l2=I0,local_grad=I1,integral_l2_error=Ix,window_l2=x,window_grad=y,window_h1=p30.sqrt_up(x*x+y*y),q_lower=lower,q_upper=upper,q_end=a.polyval(F,h)/a.polyval(B,h),q_end_error=db/b,rate_error=rateerr,path_error=patherr,Bmin=b,intercept=intercept,slope=slope)
def val(x):return Q(x['rational'])
def write(path,obj):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(m.encode(obj),indent=2));tmp.replace(path)
def main():
    cli=argparse.ArgumentParser();cli.add_argument('--archive',type=Path,default=HERE.parent/'DRNAS_GAMMA_APOST30'/'apost30_results.json');cli.add_argument('--steps',type=int,default=7);cli.add_argument('--out',type=Path,default=HERE/'split31_results.json');cli.add_argument('--restart',action='store_true');args=cli.parse_args()
    raw=args.archive.read_bytes();assert hashlib.sha256(raw).hexdigest()==ARCHIVE_SHA
    prior=json.loads(raw);nu=val(prior['nu']);h0=val(prior['h']);tol=Q(1,10**10);cap=Q(1,10**6);u=m.initial24();U=a.norm(u);v=u;t=x=y=Q(0);rows=[]
    checkpoint=args.out.with_name(args.out.stem+'_checkpoint.json')
    if args.restart:
        saved=json.loads(checkpoint.read_text());assert saved['archive_sha']==ARCHIVE_SHA
        t=val(saved['t']);x=val(saved['l2']);y=val(saved['grad']);v={tuple(k):tuple(Q(z) for z in w) for k,w in saved['state']};rows=json.loads(args.out.read_text())['records']
        assert val(rows[-1]['t'])==t and val(rows[-1]['carried_l2'])==x and val(rows[-1]['carried_grad'])==y
    assert p30.full(u,u)==a.full(u,u)
    for i in range(len(rows),args.steps):
        start=time.monotonic();h=h0 if i<len(prior['records']) else 2*h0
        for attempt in range(4):
            a.full=p30.cache_full();p=c.poly(v,nu,h,tol);R=residuals(p,nu);rec=evaluate(p,R,h,x,y,U,nu,cap)
            if rec is not None and rec['q_lower']>0:break
            if i<len(prior['records']):raise AssertionError('archived window did not pass')
            h/=2
        else:break
        endpoint=m.add(*(m.scale(z,h**j) for j,z in enumerate(p)));new=c.prune(endpoint,0,h,tol);d=m.add(new,m.scale(endpoint,-1));j0=a.norm(d);j1=gradnorm(d)
        x=m.up(rec['window_l2']+j0);y=m.up(rec['window_grad']+j1);assert y<cap;t+=h
        rec.update(t=t,source='independently recomputed archived window' if i<len(prior['records']) else 'new adaptive full-residual window',carried_l2=x,carried_grad=y,carried_h1=p30.sqrt_up(x*x+y*y),jump_l2=j0,jump_grad=j1,restart_support=len(new),support=[len(z) for z in p],attempts=attempt+1)
        if i<len(prior['records']):
            old=prior['records'][i];assert rec['support']==old['support'] and rec['q_end']==val(old['q_end']) and a.norm(d,1)==val(old['restart_jump'])
            assert rec['residual_h1']==[val(z) for z in old['R']];rec['apost30_error']=val(old['carried_error'])
        rows.append(m.encode(rec));v=new
        print(i+1,'t',float(t),'h',float(h),'L2',float(x),'grad',float(y),'H1',float(rec['carried_h1']),'qdot lower',float(rec['q_lower']),'modes',len(v),'seconds',round(time.monotonic()-start,2),flush=True)
        # Save both state and carried bounds. Full prefix remains replayable; checkpoint is not a standalone proof.
        write(args.out,dict(scope='full mean-zero periodic T3, same TURN24 datum; rational separate L2 and gradient error bounds; no R3 certificate',archive_sha=ARCHIVE_SHA,nu=nu,cap=cap,records=rows))
        write(checkpoint,dict(archive_sha=ARCHIVE_SHA,t=t,l2=x,grad=y,state=[[list(k),[str(z) for z in w]] for k,w in sorted(v.items())]))
if __name__=='__main__':main()
