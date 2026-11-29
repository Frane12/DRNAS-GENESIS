"""Independent exact verifier. Stdlib only; no generator imports."""
import hashlib,json,math
from fractions import Fraction as F

def normalize(p):
    p=list(map(F,p))
    while len(p)>1 and p[-1]==0:p.pop()
    return p or [F(0)]
def add(p,q):
    v=[F(0)]*max(len(p),len(q))
    for j,a in enumerate(p):v[j]+=a
    for j,a in enumerate(q):v[j]+=a
    return normalize(v)
def times(p,q):
    v=[F(0)]*(len(p)+len(q)-1)
    for j,a in enumerate(q):
        for i,b in enumerate(p):v[i+j]+=a*b
    return normalize(v)
def scale(p,a):return normalize([v*a for v in p])
def power(p,n):
    v=[F(1)]
    for _ in range(n):v=times(v,p)
    return v
def horner(p,l,u):
    v=[F(0)]
    for a in p[::-1]:v=add(times(v,[l,u-l]),[a])
    return v
def polys(t):
    if t['kind']=='scalar':return [normalize(t['p'])]
    if t['kind']!='matrix2':raise ValueError('kind')
    a,d,b,c=[normalize(t.get(k,['0'])) for k in ['a','d','b','c']]
    return [a,d,add(times(a,d),scale(add(times(b,b),times(c,c)),-1))]
def verify(t,cert):
    try:
        if cert['task_sha256']!=hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest():return False
        l,u=map(F,t['interval']);ps=polys(t);rows=cert['rows']
        if not l<u or not isinstance(rows,list) or len(rows)>len(ps):return False
        if cert['status']=='REFUTED':
            for row in rows:
                i=row['minor']
                if type(i)!=int or not 0<=i<len(ps):return False
                if row['status']=='REFUTED':
                    x=F(row['witness']);v=horner(ps[i],x,x)[0]
                    if l<=x<=u and v<0 and v==F(row['value']):return True
            return False
        if cert['status']!='PROVED' or len(rows)!=len(ps):return False
        for i,row in enumerate(rows):
            if row['minor']!=i or row['status']!='PROVED':return False
            leaves=row['leaves'];at=l
            if not 1<=len(leaves)<=256:return False
            for leaf in leaves:
                lo,hi=F(leaf['lo']),F(leaf['hi']);a,b,n=leaf['left'],leaf['right'],leaf['degree']
                if lo!=at or not lo<hi<=u or any(type(k)!=int or not 0<=k<=128 for k in (a,b,n)):return False
                bs=list(map(F,leaf['coeffs']));sq=normalize(leaf['square'])
                if len(bs)!=n+1 or len(sq)>65 or any(c<0 for c in bs):return False
                v=[F(0)]
                for j,c in enumerate(bs):v=add(v,scale(times(power([0,1],j),power([1,-1],n-j)),c*math.comb(n,j)))
                v=times(times(times(v,power(sq,2)),power([0,1],a)),power([1,-1],b))
                if v!=horner(ps[i],lo,hi):return False
                at=hi
            if at!=u:return False
        return True
    except (ValueError,TypeError,KeyError,ZeroDivisionError,IndexError,OverflowError):return False
