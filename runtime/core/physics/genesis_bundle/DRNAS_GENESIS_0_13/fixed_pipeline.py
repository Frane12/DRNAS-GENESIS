"""Stronger control: manually ordered fixed composition of the same primitives."""
from proof_synthesis import (Q,affine,coefficients,ev,square_extract,endpoints,validate,get_polys)
import time,hashlib,json,collections

def run(task,budget=120,seconds=10):
    l,u=validate(task);ps=get_polys(task);end=time.monotonic()+seconds;stats=collections.Counter();rows=[]
    def tick(k):
        if stats['work']>=budget or time.monotonic()>end:raise TimeoutError
        stats['work']+=1;stats[k]+=1
    for i,p in enumerate(ps):
        pending=[(l,u,0)];leaves=[];ops=collections.Counter();start=stats.copy()
        def delta():return dict(stats-start)
        def test(q,sq,a,b,path,e):
            tick('bernstein_attempts');n=len(q)-1+e;bs=coefficients(q,n)
            if min(bs)<0:return None
            ops.update(path+('BERNSTEIN',));return dict(square=list(map(str,sq)),left=a,right=b,degree=n,coeffs=list(map(str,bs)),program=list(path+('BERNSTEIN',)))
        def refute(t):return dict(status='REFUTED',witness=str(t),value=str(ev(p,t)),minor=i,stats=delta())
        try:
            bad=None
            for k in range(33):
                t=l+(u-l)*Q(k,32);stats['probes']+=1
                if ev(p,t)<0:bad=t;break
            if bad is not None:rows.append(refute(bad));break
            while pending:
                a,b,dep=pending.pop();q=affine(p,a,b);stats['intervals']+=1
                for t in (a,(a+b)/2,b):
                    stats['probes']+=1
                    if ev(p,t)<0:bad=t;break
                if bad is not None:break
                proof=test(q,(Q(1),),0,0,(),0)
                if proof is None:
                    tick('square_attempts');sq,r=square_extract(q);path=('SQUARE',) if len(sq)>1 else ()
                    tick('endpoint_attempts');r,aa,bb=endpoints(r);path+=('ENDPOINT',) if aa+bb else ()
                    for e in (0,2,4):
                        # Avoid repeated identical direct test.
                        if not path and e==0:continue
                        proof=test(r,sq,aa,bb,path+('ELEVATE',)*(e//2),e)
                        if proof:break
                if proof:leaves.append(dict(lo=str(a),hi=str(b),**proof));continue
                if dep>=7:raise TimeoutError
                tick('splits');ops['SPLIT']+=1;m=(a+b)/2;pending.extend([(m,b,dep+1),(a,m,dep+1)])
            if bad is not None:rows.append(refute(bad));break
            rows.append(dict(status='PROVED',minor=i,leaves=leaves,operators=dict(ops),stats=delta()))
        except TimeoutError:rows.append(dict(status='UNKNOWN',minor=i,reason='work, time or depth limit',stats=delta()))
    status='REFUTED' if any(r['status']=='REFUTED' for r in rows) else 'PROVED' if len(rows)==len(ps) and all(r['status']=='PROVED' for r in rows) else 'UNKNOWN'
    return dict(status=status,mode='fixed_pipeline',task_sha256=hashlib.sha256(json.dumps(task,sort_keys=True,separators=(',',':')).encode()).hexdigest(),rows=rows,work=stats['work'])
