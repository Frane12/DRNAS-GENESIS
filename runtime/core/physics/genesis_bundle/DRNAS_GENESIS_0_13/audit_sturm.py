"""Independent rational arithmetic verifier for univariate Sturm certificates."""
import hashlib,json
from fractions import Fraction as F
from audit_proof_synthesis import normalize,add,times,scale,power,horner,polys,verify as verify_witness

def remainder(p,q):
    p=normalize(p);q=normalize(q)
    if not any(q):raise ZeroDivisionError
    while any(p) and len(p)>=len(q):
        k=len(p)-len(q);c=p[-1]/q[-1]
        p=add(p,[F(0)]*k+scale(q,-c))
    return p

def signs_at(seq,x):
    s=[]
    for p in seq:
        v=horner(p,x,x)[0]
        if v:s.append(1 if v>0 else -1)
    return sum(a!=b for a,b in zip(s,s[1:]))
def count_roots(p):
    p=normalize(p);q=normalize([i*p[i] for i in range(1,len(p))]);seq=[p]
    if any(q):
        seq.append(q)
        while True:
            r=scale(remainder(seq[-2],seq[-1]),-1)
            if not any(r):break
            seq.append(r)
    return signs_at(seq,F(0))-signs_at(seq,F(1))

def verify(t,c):
    if c.get('status')=='REFUTED':return verify_witness(t,c)
    try:
        if c['status']!='PROVED' or c['task_sha256']!=hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest():return False
        l,u=map(F,t['interval']);p=polys(t);rows=c['rows']
        if not l<u or len(p)!=len(rows):return False
        for i,(q,r) in enumerate(zip(p,rows)):
            if r['minor']!=i or r['status']!='PROVED':return False
            a,b=r['left'],r['right'];sq=normalize(r['square']);h=normalize(r['residual'])
            if any(type(v)!=int or not 0<=v<=64 for v in (a,b)) or max(len(sq),len(h))>65:return False
            reconstructed=times(times(times(power(sq,2),power([0,1],a)),power([1,-1],b)),h)
            if reconstructed!=horner(q,l,u):return False
            if any(h) and (horner(h,F(0),F(0))[0]<=0 or horner(h,F(1),F(1))[0]<=0 or count_roots(h)!=0):return False
        return True
    except (KeyError,ValueError,TypeError,IndexError,ZeroDivisionError,OverflowError):return False
