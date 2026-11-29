"""Independent rational polynomial checker, no SymPy imports."""
from fractions import Fraction as Q
import hashlib,json

def digest(t):return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def add(a,b):
    r=a.copy()
    for e,c in b.items():r[e]=r.get(e,Q(0))+c
    return {e:c for e,c in r.items() if c}
def mul(a,b):
    r={}
    for e,c in a.items():
        for f,d in b.items():
            g=tuple(i+j for i,j in zip(e,f));r[g]=r.get(g,Q(0))+c*d
    return {e:c for e,c in r.items() if c}
def parse(a,n):
    r={}
    for c,e in a:
        assert len(e)==n and all(type(i)==int and 0<=i<=20 for i in e) and type(c)==str
        r=add(r,{tuple(e):Q(c)})
    return r
def diff(p,i):
    r={}
    for e,c in p.items():
        if e[i]:
            f=list(e);f[i]-=1;r[tuple(f)]=c*e[i]
    return r
def D(p,n):
    assert not diff(p,n-1)
    r={}
    for i in range(n-1):r=add(r,mul(diff(p,i),{tuple(int(j==i+1) for j in range(n)):Q(1)}))
    return r
def Dt(p,F,n):
    r={}; last=max((i for e in p for i,v in enumerate(e) if v),default=0)
    for i in range(last+1):
        r=add(r,mul(diff(p,i),F))
        if i<last:F=D(F,n)
    return r
def verify(t,c):
    try:
        n=t['variables']; assert n==9 and t['boundary']=='periodic' and c['task_sha256']==digest(t)
        F,p,f,d=[parse(x,n) for x in [t['field'],c['density'],c['flux'],c['dissipation']]]
        assert p and (0,)*n not in p
        assert Dt(p,F,n)==add(D(f,n),{e:-v for e,v in d.items()})
        if c['kind']=='conserved':return not d
        if c['kind']=='nonincreasing':return bool(d) and all(v>0 and all(i%2==0 for i in e) for e,v in d.items())
        return False
    except (AssertionError,ValueError,KeyError,TypeError,ZeroDivisionError):return False
