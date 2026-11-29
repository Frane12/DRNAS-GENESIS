"""NS61 experimental time-ordered bootstrap on NS60 exact Fourier algebra."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, factorial
from hashlib import sha256
import json
from . import ns_fourier as ns, ns60
S=10**24
VERSION='ns61-time-ordered-v1'
def digest(task):
    return sha256(json.dumps(task,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def down(x): return F(floor(x*S),S)
def up(x): return F(ceil(x*S),S)
@lru_cache(maxsize=32768)
def expneg(x):
    """Outward rational enclosure of exp(-x), x >= 0."""
    if x<0: raise ValueError('negative argument')
    n=0
    while x>1: x/=2; n+=1
    term=total=F(1)
    for i in range(1,25):
        term *= -x/i; total += term
    hi=up(total); lo=down(total+term*(-x)/25)
    for _ in range(n):
        lo=down(lo*lo); hi=up(hi*hi)
    return lo,hi
@lru_cache(maxsize=65536)
def tail_term(rate,power,t):
    if rate<=0 or power<0: raise ValueError('nondecaying reference')
    poly=sum((F(factorial(power),factorial(i)*rate**(power-i+1))*t**i for i in range(power+1)),F(0))
    lo,hi=expneg(rate*t)
    return down(poly*lo),up(poly*hi)
def tail(poly,t):
    lo=hi=F(0)
    for (rate,power),c in poly.items():
        a,b=tail_term(rate,power,t)
        lo+=down(c*(a if c>=0 else b)); hi+=up(c*(b if c>=0 else a))
    if hi<0: raise ArithmeticError('negative upper integral')
    return max(F(0),lo),hi
def square(poly,check=lambda:None):
    if len(poly)**2>ns60.PAIR_LIMIT: raise ns.WorkLimit('envelope product budget')
    out=defaultdict(F)
    for (m,h),x in poly.items():
        check()
        for (n,g),y in poly.items(): out[m+n,h+g]+=x*y
    return {k:v for k,v in out.items() if v}
def partitions(w):
    rate=max((r for (_,r,_,_) in w),default=1)
    t=F(1,32*rate); out=[F(0)]
    while t<8:
        out.append(t); t*=2
    out.append(t)
    return out
def intervals(ref,defect,w,check=lambda:None):
    f=ns60.envelope(defect,True,check); a2=square(ns60.envelope(ref,False,check),check)
    ts=partitions(w); ft=[]; jt=[]
    for t in ts:
        check();ft.append(tail(f,t));jt.append(tail(a2,t)[1])
    ft.append((F(0),F(0))) # exact zero tail at infinity
    return [(max(F(0),ft[i][1]-ft[i+1][0]),jt[i]) for i in range(len(ts))]
def score(rows,q):
    den=1-q-ns.DIFFUSION_RESERVE
    if den<=0: return None
    total=F(0)
    for mass,j in rows:
        if not mass: continue
        e=ns.ratio_bound(q,j,q) # upper bound on exp(j/den)
        if e is None:return None
        total+=up(mass*e)
    return up(total/q)
def search(task,check=lambda:None):
    _,order,w=ns.parse(task)
    if order!=3: raise ValueError('requires opt-in max_order=3')
    records=[]
    candidates=[(F(1),F(1)),(F(0),F(0)),*((a,F(0)) for a in ns60.FIRST),*(ab for ab in ns60.SECOND if ab!=(1,1))]
    ww=ns60.nonlinear(w,w,check);c=ns.duhamel(ww)
    wc=ns.combine((1,ns60.nonlinear(w,c,check)),(1,ns60.nonlinear(c,w,check)))
    cc=ns60.nonlinear(c,c,check);d=ns.duhamel(wc)
    wd=ns.combine((1,ns60.nonlinear(w,d,check)),(1,ns60.nonlinear(d,w,check)))
    cd=ns.combine((1,ns60.nonlinear(c,d,check)),(1,ns60.nonlinear(d,c,check)))
    dd=ns60.nonlinear(d,d,check)
    for a,b in candidates:
        check();ref=ns.combine((1,w),(a,c),(b,d))
        defect=ns.combine((1-a,ww),(a-b,wc),(a*a,cc),(b,wd),(a*b,cd),(b*b,dd))
        rows=intervals(ref,defect,w,check)
        scores=[(v,q) for q in ns.CAPS if (v:=score(rows,q)) is not None]
        if not scores: continue
        val,q=min(scores); rec={'alpha':str(a),'beta':str(b),'cap':str(q),'ratio_upper_ppm':ceil(val*10**6)};records.append(rec)
        if val<1:
            return dict(rec,task_sha256=digest(task),method=VERSION),records
    return None,records
def verify(task,cert):
    try:
        if set(cert)!={'alpha','beta','cap','ratio_upper_ppm','task_sha256','method'} or cert['task_sha256']!=digest(task) or cert['method']!=VERSION:return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        a,b,q=(ns.rational(cert[k]) for k in ('alpha','beta','cap'))
        if not ns60.valid_recipe(a,b,F(0),'none') or q not in ns.CAPS:return False
        ref=ns60.recipe(w,a,b,F(0),'none')
        if ns.initial(ref)!=ns.initial(w) or any(ns.dot(k,v) for (k,_,_,_),v in ref.items()):return False
        rows=intervals(ref,ns60.direct_defect(ref),w)
        val=score(rows,q)
        return val is not None and val<1 and type(cert['ratio_upper_ppm']) is int and ceil(val*10**6)==cert['ratio_upper_ppm']
    except (ValueError,TypeError,KeyError,ArithmeticError):return False
