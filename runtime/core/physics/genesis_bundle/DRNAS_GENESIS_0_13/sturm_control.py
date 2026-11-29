"""Exact univariate reference using square extraction, endpoint factors and Sturm root counts."""
import time,json,hashlib,argparse
from pathlib import Path
from proof_synthesis import Q,validate,get_polys,affine,square_extract,endpoints,ev,sym
from sympy import Rational

def run(t,budget=120,seconds=10):
    l,u=validate(t);rows=[];work=0;deadline=time.monotonic()+seconds
    def tick():
        nonlocal work
        if work>=budget or time.monotonic()>deadline:raise TimeoutError
        work+=1
    for i,p in enumerate(get_polys(t)):
        try:
            q=affine(p,l,u);tick();sq,h=square_extract(q);tick();h,a,b=endpoints(h)
            tick()
            if not any(h) or (ev(h,Q(0))>0 and ev(h,Q(1))>0 and sym(h).count_roots(0,1)==0):
                rows.append(dict(minor=i,status='PROVED',square=list(map(str,sq)),left=a,right=b,residual=list(map(str,h))));continue
            # Isolate roots of original polynomial and sample gaps; never accept a floating-point witness.
            tick();ivs=sym(q).intervals(eps=Rational(1,10**20),inf=0,sup=1)
            pts=sorted({Q(0),Q(1)}|{Q(str(k)) for iv,m in ivs for k in iv});pts=sorted(set(pts)|{(a+b)/2 for a,b in zip(pts,pts[1:])})
            found=False
            for v in pts:
                tick();w=l+(u-l)*v;value=ev(p,w)
                if value<0:rows.append(dict(minor=i,status='REFUTED',witness=str(w),value=str(value)));found=True;break
            if found:break
            rows.append(dict(minor=i,status='UNKNOWN',reason='no exact witness within isolation precision'))
        except TimeoutError:rows.append(dict(minor=i,status='UNKNOWN',reason='budget or time'));break
    status='REFUTED' if any(r['status']=='REFUTED' for r in rows) else 'PROVED' if len(rows)==len(get_polys(t)) and all(r['status']=='PROVED' for r in rows) else 'UNKNOWN'
    return dict(status=status,mode='sturm_reference',work=work,rows=rows,task_sha256=hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest())

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--budget',type=int,default=120);p.add_argument('--seconds',type=float,default=10);p.add_argument('--audit');a=p.parse_args();t=json.loads(Path(a.task).read_text());
    if a.audit:
        from audit_sturm import verify
        ok=verify(t,json.loads(Path(a.audit).read_text()));print(json.dumps({'accepted':ok}));return 0 if ok else 1
    print(json.dumps(run(t,a.budget,a.seconds),indent=2));return 0
if __name__=='__main__':raise SystemExit(main())
