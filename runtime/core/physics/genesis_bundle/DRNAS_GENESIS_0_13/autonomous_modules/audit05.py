"""Independent exact checker. Only Python stdlib. No symbolic generator imports."""
from fractions import Fraction as Q
from itertools import permutations
import json,hashlib,re

def rat(a):
    if type(a) is not str or not re.fullmatch(r'[+-]?\d{1,100}(?:/[1-9]\d{0,99})?',a): raise ValueError('rational')
    return Q(a)
def digest(t): return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def add(*ps):
    r={}
    for p in ps:
        for m,c in p.items(): r[m]=r.get(m,Q(0))+c
    return {m:c for m,c in r.items() if c}
def scale(p,c): return {m:v*c for m,v in p.items() if v*c}
def mul(p,q):
    r={}
    for a,c in p.items():
        for b,d in q.items():
            m=tuple(i+j for i,j in zip(a,b));r[m]=r.get(m,Q(0))+c*d
    if len(r)>1024: raise ValueError('term limit')
    return {m:c for m,c in r.items() if c}
def diff(p,i): return {tuple(k-(j==i) for j,k in enumerate(m)):c*m[i] for m,c in p.items() if m[i]}
def lin(row):
    n=len(row);return {tuple(int(i==j) for j in range(n)):c for i,c in enumerate(row) if c}
def sub(p,M):
    n=len(M);v=[lin(row) for row in M]; r={}
    for m,c in p.items():
        a={(0,)*n:c}
        for b,k in zip(v,m):
            for _ in range(k):a=mul(a,b)
        r=add(r,a)
    return r
def lie(p,F):return add(*(mul(diff(p,i),f) for i,f in enumerate(F)))
def encode(p):return [[str(c),list(m)] for m,c in sorted(p.items())]
def decode(rows,n,d):
    if type(rows) is not list or len(rows)>256:raise ValueError('polynomial')
    p={}
    for row in rows:
        if type(row) is not list or len(row)!=2:raise ValueError('term')
        c,m=row
        if type(m) is not list or len(m)!=n or any(type(i) is not int or i<0 for i in m) or sum(m)>d:raise ValueError('powers')
        m=tuple(m)
        if m in p:raise ValueError('duplicate')
        p[m]=rat(c)
    return {m:c for m,c in p.items() if c}
def matrix(a,n):
    if type(a) is not list or len(a)!=n or any(type(r) is not list or len(r)!=n for r in a):raise ValueError('matrix')
    return [[rat(x) for x in r] for r in a]
def det(A):
    n=len(A);s=Q(0)
    for p in permutations(range(n)):
        q=Q((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)))
        for i,j in enumerate(p):q*=A[i][j]
        s+=q
    return s
def pd(A):return all(det([r[:k] for r in A[:k]])>0 for k in range(1,len(A)+1))
def quad(A):
    n=len(A);r={}
    for i in range(n):
        for j in range(n):
            m=tuple((k==i)+(k==j) for k in range(n));r[m]=r.get(m,Q(0))+A[i][j]
    return {m:c for m,c in r.items() if c}
def as_quad(p,n):
    if any(sum(m)!=2 for m in p):return None
    A=[[Q(0)]*n for _ in range(n)]
    for m,c in p.items():
        i,j=[k for k,e in enumerate(m) for _ in range(e)];A[i][j]=A[j][i]=c if i==j else c/2
    return A
def positive(p,n):
    if not p or (0,)*n in p:return False
    A=as_quad(p,n)
    if A is not None and pd(A):return True
    return all(c>0 and all(k%2==0 for k in m) for m,c in p.items()) and all(any(m[i]>0 and sum(m)==m[i] for m in p) for i in range(n))
def nonnegative(p,n):return all(c>0 and all(k%2==0 for k in m) for m,c in p.items()) or positive(p,n)
def parse(t):
    if type(t) is not dict or set(t)!={'n','field'} or type(t['n']) is not int or not 2<=t['n']<=3:raise ValueError('task')
    n=t['n']
    if type(t['field']) is not list or len(t['field'])!=n:raise ValueError('field')
    f=[decode(p,n,3) for p in t['field']]
    if any((0,)*n in p for p in f):raise ValueError('origin must be equilibrium')
    return n,f
def verify(t,c):
    try:
        if type(c) is not dict or set(c)!={'task_sha256','T','inverse','transformed_field','V_y','V_x','lie_y','lie_x','claim'} or c['task_sha256']!=digest(t):return False
        n,F=parse(t);T=matrix(c['T'],n);B=matrix(c['inverse'],n)
        if not det(T) or any(sum(B[i][k]*T[k][j] for k in range(n))!=int(i==j) for i in range(n) for j in range(n)):return False
        Ft=[sub(p,T) for p in F];G=[add(*(scale(p,b) for p,b in zip(Ft,row))) for row in B]
        if G!=[decode(p,n,3) for p in c['transformed_field']]:return False
        V=decode(c['V_y'],n,4); W=decode(c['V_x'],n,4); L=lie(V,G); R=lie(W,F)
        if not positive(V,n) or W!=sub(V,B) or R!=sub(L,B) or L!=decode(c['lie_y'],n,6) or R!=decode(c['lie_x'],n,6):return False
        minus=scale(L,-1)
        claim='STRICT_DECAY' if positive(minus,n) else 'NONINCREASING' if nonnegative(minus,n) else None
        return claim is not None and claim==c['claim']
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,RecursionError):return False
