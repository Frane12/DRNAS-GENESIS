"""DRNAS-MATH 0.4 pilot: rational congruence chains, not a native NHC claim."""
import json, hashlib, re
from fractions import Fraction as Q


def rat(v):
    if type(v) is int and abs(v)<=10**8: return Q(v)
    if type(v) is str and re.fullmatch(r'[+-]?[0-9]{1,9}(?:/[1-9][0-9]{0,8})?',v): return Q(v)
    raise ValueError('bounded rational required')


def matrix(raw,n=None):
    if type(raw) is not list or not 1<=len(raw)<=4 or (n is not None and len(raw)!=n): raise ValueError('matrix size')
    n=len(raw)
    if any(type(r) is not list or len(r)!=n for r in raw): raise ValueError('square matrix required')
    return [[rat(v) for v in r] for r in raw]


def parse(t):
    if type(t) is not dict or set(t)!={'matrix','transforms'}: raise ValueError('task schema')
    A=matrix(t['matrix']); n=len(A)
    if any(A[i][j]!=A[j][i] for i in range(n) for j in range(n)): raise ValueError('symmetric matrix required')
    ts=t['transforms']
    if type(ts) is not list or not 1<=len(ts)<=8: raise ValueError('chain length')
    return A,[matrix(s,n) for s in ts]


def digest(t): return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def encode(A): return [[str(v) for v in r] for r in A]


def generate(task):
    # SymPy generator; independent Fraction-only verifier is in verify04.py.
    import sympy as S
    A,ts=parse(task); A=S.Matrix(A); steps=[]
    for T in ts:
        T=S.Matrix(T); d=T.det()
        if d==0: return {'status':'UNKNOWN','reason':'SINGULAR_TRANSFORM','claims':[]}
        A=T.T*A*T
        steps.append({'det':str(d),'matrix':encode(A.tolist())})
    return {'status':'CANDIDATE','task_sha256':digest(task),'steps':steps}


def native_tasks(task,certificate):
    from .verify04 import verify
    if not verify(task,certificate): raise ValueError('unverified chain')
    A,_=parse(task)
    # No verdict is manufactured: these are inputs for the existing CORE matrix route.
    return [{'op':'matrix_pd','matrix':encode(A)}, {'op':'matrix_pd','matrix':certificate['steps'][-1]['matrix']}]
