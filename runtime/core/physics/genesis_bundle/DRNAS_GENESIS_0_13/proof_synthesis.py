"""Exact bounded synthesis of polynomial positivity proof programs (GENESIS 0.12)."""
import argparse, collections, hashlib, json, math, time, sys
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import sympy as sp
x=sp.Symbol('x')
MODES=('bernstein','factor','composed')

def tr(p):
    p=list(map(Q,p))
    while len(p)>1 and p[-1]==0:p.pop()
    return tuple(p or [Q(0)])
def plus(p,q):return tr((p[i] if i<len(p) else 0)+(q[i] if i<len(q) else 0) for i in range(max(len(p),len(q))))
def mul(p,q):
    a=[Q(0)]*(len(p)+len(q)-1)
    for i,v in enumerate(p):
        for j,w in enumerate(q):a[i+j]+=v*w
    return tr(a)
def neg(p):return tr(-v for v in p)
def scale(p,c):return tr(v*c for v in p)
def ev(p,t):
    v=Q(0)
    for a in reversed(p):v=v*t+a
    return v
def affine(p,l,u):
    a=[Q(0)]*len(p)
    for k,v in enumerate(p):
        for j in range(k+1):a[j]+=v*math.comb(k,j)*l**(k-j)*(u-l)**j
    return tr(a)
def coefficients(p,n):
    return tuple(sum(p[j]*Q(math.comb(i,j),math.comb(n,j)) for j in range(min(i,len(p)-1)+1)) for i in range(n+1))
def sym(p):return sp.Poly.from_list([sp.Rational(v.numerator,v.denominator) for v in reversed(p)],x,domain='QQ')
def fromsym(p):return tr(Q(str(v)) for v in reversed(p.all_coeffs()))
@lru_cache(maxsize=4096)
def square_extract(p):
    if len(p)<2:return (Q(1),),p
    c,fs=sym(p).sqf_list();a=sp.Poly(1,x,domain='QQ');b=sp.Poly(c,x,domain='QQ')
    for f,n in fs:
        a*=f**(n//2);b*=f**(n%2)
    return fromsym(a),fromsym(b)
def endpoints(p):
    if not any(p):return p,0,0
    a=b=0
    while len(p)>1 and p[0]==0:p=p[1:];a+=1
    while len(p)>1 and ev(p,Q(1))==0:
        # divide by (1-x), coefficient prefix sums
        p=tr(sum(p[:i+1]) for i in range(len(p)-1));b+=1
    return p,a,b

def get_polys(task):
    if task['kind']=='scalar':return [tr(task['p'])]
    if task['kind']=='matrix2':
        a,d,b,c=(tr(task.get(k,['0'])) for k in ('a','d','b','c'))
        return [a,d,plus(plus(mul(a,d),neg(mul(b,b))),neg(mul(c,c)))]
    raise ValueError('kind')
def validate(t):
    if t['kind'] not in ('scalar','matrix2'):raise ValueError('kind')
    keys=['p'] if t['kind']=='scalar' else ['a','d','b','c']
    for k in keys:
        v=t.get(k,['0'])
        if not isinstance(v,list) or not 1<=len(v)<=17 or any(len(str(s))>100 for s in v):raise ValueError('polynomial bounds')
        for s in v:Q(s)
    l,u=map(Q,t['interval'])
    if not l<u or max(abs(l),abs(u))>100:raise ValueError('interval')
    return l,u

def solve_poly(p,l,u,mode,budget,deadline,max_depth=7):
    # One budget per scalar principal minor; charge each Bernstein attempt and each
    # factor operation. Exact rational negative samples use the same fixed probes.
    stats=collections.Counter();leaves=[];pending=[(l,u,0)];trace=collections.Counter()
    def tick(key):
        if stats['work']>=budget or time.monotonic()>deadline:raise TimeoutError
        stats['work']+=1;stats[key]+=1
    def leaf(q):
        # State = residual polynomial, extracted square, endpoint powers, elevation,
        # operator trace. Search does not use labels or expected answers.
        start=(q,(Q(1),),0,0,0,())
        queue=collections.deque([start]);seen=set()
        while queue:
            r,sq,a,b,e,path=queue.popleft();key=(r,sq,a,b,e)
            if key in seen:continue
            seen.add(key);tick('bernstein_attempts')
            n=len(r)-1+e;bs=coefficients(r,n)
            if min(bs)>=0:
                trace.update(path+('BERNSTEIN',))
                return dict(square=list(map(str,sq)),left=a,right=b,degree=n,coeffs=list(map(str,bs)),program=list(path+('BERNSTEIN',)))
            if mode in ('factor','composed') and e==0:
                if mode=='factor' and path:
                    # Fixed order baseline: after square, allow only endpoints.
                    allowed_square=False
                else:allowed_square=True
                if allowed_square and 'SQUARE' not in path:
                    tick('square_attempts');z,h=square_extract(r)
                    if len(z)>1:queue.append((h,mul(sq,z),a,b,0,path+('SQUARE',)))
                if 'ENDPOINT' not in path:
                    tick('endpoint_attempts');h,aa,bb=endpoints(r)
                    if aa+bb:queue.append((h,sq,a+aa,b+bb,0,path+('ENDPOINT',)))
            if mode!='factor' and e<4:
                queue.append((r,sq,a,b,e+2,path+('ELEVATE',)))
        return None
    try:
        # Common cheap exact adversarial probes, separate from search-state work.
        for i in range(33):
            t=l+(u-l)*Q(i,32);stats['probes']+=1
            if ev(p,t)<0:return dict(status='REFUTED',witness=str(t),value=str(ev(p,t)),stats=dict(stats))
        while pending:
            a,b,depth=pending.pop();q=affine(p,a,b);stats['intervals']+=1
            for t in (a,(a+b)/2,b):
                stats['probes']+=1
                if ev(p,t)<0:return dict(status='REFUTED',witness=str(t),value=str(ev(p,t)),stats=dict(stats))
            proof=leaf(q)
            if proof is not None:leaves.append(dict(lo=str(a),hi=str(b),**proof));continue
            if mode=='factor' or depth>=max_depth:return dict(status='UNKNOWN',reason='no certificate at permitted depth',stats=dict(stats))
            tick('splits');trace['SPLIT']+=1;m=(a+b)/2;pending.extend([(m,b,depth+1),(a,m,depth+1)])
        return dict(status='PROVED',leaves=leaves,operators=dict(trace),stats=dict(stats))
    except TimeoutError:return dict(status='UNKNOWN',reason='work or time limit',stats=dict(stats))

def run(task,mode='composed',budget=120,seconds=10):
    l,u=validate(task);p=get_polys(task);end=time.monotonic()+seconds;rows=[];remaining=budget
    for i,poly in enumerate(p):
        row=solve_poly(poly,l,u,mode,remaining,end);row['minor']=i;rows.append(row);remaining-=row['stats'].get('work',0)
        if row['status']=='REFUTED':break
    status='REFUTED' if any(r['status']=='REFUTED' for r in rows) else 'PROVED' if len(rows)==len(p) and all(r['status']=='PROVED' for r in rows) else 'UNKNOWN'
    return dict(status=status,mode=mode,task_sha256=hashlib.sha256(json.dumps(task,sort_keys=True,separators=(',',':')).encode()).hexdigest(),rows=rows,work=budget-remaining)

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=10);p.add_argument('--budget',type=int,default=120);p.add_argument('--mode',choices=MODES,default='composed');p.add_argument('--audit');a=p.parse_args();t=json.loads(Path(a.task).read_text())
    if not 0<a.seconds<=600 or not 1<=a.budget<=100000:p.error('budget')
    if a.audit:
        from audit_proof_synthesis import verify
        ok=verify(t,json.loads(Path(a.audit).read_text()));print(json.dumps({'accepted':ok}));return 0 if ok else 1
    print(json.dumps(run(t,a.mode,a.budget,a.seconds),indent=2));return 0
if __name__=='__main__':raise SystemExit(main())
