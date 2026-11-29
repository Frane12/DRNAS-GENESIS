"""DRNAS-MATH 0.2 research DSL: bounded polynomial synthesis, exact independent audit."""
import json, hashlib, re, itertools, math
from fractions import Fraction as Q
from functools import reduce

MAX_N=4; MAX_D=4; MAX_TERMS=256; MAX_NODES=512

def rat(v):
    if type(v) is int and abs(v)<=10**8: return Q(v)
    if type(v) is str and re.fullmatch(r'[+-]?\d{1,9}(?:/[1-9]\d{0,8})?',v): return Q(v)
    raise ValueError('bounded rational required')
def vars_ok(names):
    if type(names) is not list or not 1<=len(names)<=MAX_N or any(type(x) is not str or not re.fullmatch(r'[a-z][a-z0-9_]{0,15}',x) for x in names) or len(set(names))!=len(names): raise ValueError('variable declaration')
def digest(x): return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def add(*ps):
    d={}
    for p in ps:
        for m,c in p.items(): d[m]=d.get(m,Q(0))+c
    return {m:c for m,c in d.items() if c}
def mul(a,b):
    d={}
    for m,c in a.items():
        for n,v in b.items():
            k=tuple(i+j for i,j in zip(m,n)); d[k]=d.get(k,Q(0))+c*v
    if len(d)>MAX_TERMS: raise ValueError('term budget')
    return {m:c for m,c in d.items() if c}
def derivative(p,i):
    return {tuple(v-(j==i) for j,v in enumerate(m)):c*m[i] for m,c in p.items() if m[i]}
def compile_exact(ast,names):
    vars_ok(names); n=len(names); zero=(0,)*n; budget=MAX_NODES
    def walk(a,depth=0):
        nonlocal budget
        budget-=1
        if budget<0 or depth>24 or type(a) is not list or not a: raise ValueError('expression budget or syntax')
        op=a[0]
        if op=='q' and len(a)==2: p={zero:rat(a[1])}
        elif op=='v' and len(a)==2 and a[1] in names: p={tuple(int(i==names.index(a[1])) for i in range(n)):Q(1)}
        elif op in ('+','*') and 2<=len(a)<=65:
            seq=[walk(t,depth+1) for t in a[1:]]; p=add(*seq) if op=='+' else reduce(mul,seq,{zero:Q(1)})
        elif op=='^' and len(a)==3 and type(a[2]) is int and 0<=a[2]<=MAX_D:
            b=walk(a[1],depth+1); p=reduce(mul,[b]*a[2],{zero:Q(1)})
        else: raise ValueError('unsupported expression')
        if len(p)>MAX_TERMS or any(sum(m)>MAX_D for m in p): raise ValueError('polynomial budget')
        return {m:c for m,c in p.items() if c}
    return walk(ast)
def parse(task):
    if type(task) is not dict or set(task)!={'vars','field','degree'}: raise ValueError('task schema')
    names=task['vars']; vars_ok(names); d=task['degree']
    if type(d) is not int or not 1<=d<=MAX_D or type(task['field']) is not list or len(task['field'])!=len(names): raise ValueError('task bounds')
    return names,[compile_exact(x,names) for x in task['field']],d

def exact_lie(p,f): return add(*(mul(derivative(p,i),g) for i,g in enumerate(f)))
def even_signed(p,sign=1): return all(c*sign>0 and all(v%2==0 for v in m) for m,c in p.items())
def coercive(p,n):
    # sufficient global positive-definite certificate, with positive pure even powers in every variable
    return bool(p) and (0,)*n not in p and even_signed(p) and all(any(m[i]>0 and sum(m)==m[i] for m in p) for i in range(n))
def strict_decay(p,n): return coercive({m:-c for m,c in p.items()},n)
def classify(p,lie,n):
    if not p or not any(sum(m) for m in p): return None
    if not lie: return 'INVARIANT'
    if coercive(p,n) and even_signed(lie,-1): return 'STRICT_LYAPUNOV' if strict_decay(lie,n) else 'NONINCREASING_LYAPUNOV'
    return None

def sparse(p): return [[str(c),list(m)] for m,c in sorted(p.items())]
def encode_poly(p,names):
    return ['+', *[['*',['q',str(c)], *[['^',['v',name],k] for name,k in zip(names,m) if k]] for m,c in sorted(p.items())]] if p else ['q','0']

def verify(task,cert):
    try:
        if type(cert) is not dict or set(cert)!={'task_sha256','expr','lie','claim'} or digest(task)!=cert['task_sha256']: return False
        names,f,d=parse(task); p=compile_exact(cert['expr'],names)
        if any(sum(m)>d for m in p): return False
        lie=exact_lie(p,f)
        return json.dumps(cert['lie'],allow_nan=False)==json.dumps(sparse(lie),allow_nan=False) and cert['claim']==classify(p,lie,len(names)) and cert['claim'] is not None
    except (ValueError,TypeError,ArithmeticError,KeyError,RecursionError): return False

