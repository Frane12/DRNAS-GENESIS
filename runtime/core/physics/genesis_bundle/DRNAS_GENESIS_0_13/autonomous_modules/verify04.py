"""Independent exact arithmetic, no SymPy or generator invocation."""
from fractions import Fraction as Q
from itertools import permutations
from .math04 import parse, digest, encode


def det(A):
    n=len(A); s=Q(0)
    for p in permutations(range(n)):
        sign=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        v=Q(sign)
        for i,j in enumerate(p): v*=A[i][j]
        s+=v
    return s


def congruence(A,T):
    n=len(A)
    return [[sum((T[k][i]*A[k][l]*T[l][j] for k in range(n) for l in range(n)),Q(0)) for j in range(n)] for i in range(n)]


def verify(t,c):
    try:
        A,ts=parse(t)
        if type(c) is not dict or set(c)!={'status','task_sha256','steps'} or c['status']!='CANDIDATE' or c['task_sha256']!=digest(t): return False
        if type(c['steps']) is not list or len(c['steps'])!=len(ts): return False
        for T,row in zip(ts,c['steps']):
            d=det(T)
            if not d: return False
            A=congruence(A,T)
            if row!={'det':str(d),'matrix':encode(A)}: return False
        return True
    except (ValueError,TypeError,KeyError,ArithmeticError,RecursionError): return False
