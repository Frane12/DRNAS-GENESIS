"""Independent Fraction-only congruence certificate checker."""
from fractions import Fraction as Q
import hashlib,json,re

def digest(t): return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def rat(x,cap=256):
    if type(x) is int: v=Q(x)
    elif type(x) is str and len(x)<=160 and re.fullmatch(r'[+-]?[0-9]+(?:/[1-9][0-9]*)?',x): v=Q(x)
    else: raise ValueError('rational')
    if max(abs(v.numerator).bit_length(),v.denominator.bit_length())>cap: raise ValueError('rational bound')
    return v
def matrix(a,n=None,cap=256):
    if type(a) is not list or not 1<=len(a)<=6 or n is not None and len(a)!=n: raise ValueError('size')
    n=len(a)
    if any(type(r) is not list or len(r)!=n for r in a): raise ValueError('square')
    return [[rat(x,cap) for x in r] for r in a]
def parse(t):
    if type(t) is not dict or set(t)!={'matrix'}: raise ValueError('task')
    a=matrix(t['matrix'],cap=32); n=len(a)
    if any(a[i][j]!=a[j][i] for i in range(n) for j in range(i)): raise ValueError('symmetric')
    return a
def det(a):
    a=[r[:] for r in a]; n=len(a); d=Q(1)
    for i in range(n):
        p=next((j for j in range(i,n) if a[j][i]),None)
        if p is None: return Q(0)
        if p!=i: a[i],a[p]=a[p],a[i]; d=-d
        v=a[i][i]; d*=v
        for j in range(i+1,n):
            f=a[j][i]/v
            for k in range(i+1,n): a[j][k]-=f*a[i][k]
    return d
def mul(a,b):
    return [[sum((x*y for x,y in zip(r,c)),Q(0)) for c in zip(*b)] for r in a]
def verify(t,c):
    try:
        a=parse(t); n=len(a)
        if type(c) is not dict or set(c)!={'task_sha256','steps','inertia'} or c['task_sha256']!=digest(t): return False
        if type(c['steps']) is not list or len(c['steps'])>3*n: return False
        for row in c['steps']:
            if type(row) is not dict or set(row)!={'transform','matrix','reason'} or row['reason'] not in ('create_pivot','swap_pivot','eliminate_cross_terms'): return False
            T=matrix(row['transform'],n)
            if not det(T): return False
            a=mul(list(zip(*T)),mul(a,T))
            if a!=matrix(row['matrix'],n): return False
        if any(a[i][j] for i in range(n) for j in range(n) if i!=j): return False
        d=[a[i][i] for i in range(n)]; v=c['inertia']
        return type(v) is list and len(v)==3 and all(type(i) is int for i in v) and v==[sum(x>0 for x in d),sum(x<0 for x in d),sum(x==0 for x in d)]
    except (ValueError,TypeError,KeyError,ArithmeticError,RecursionError): return False
