"""AR08 certificate checker. Python stdlib only, exact rational polynomials.
A certificate proves equivalence on a specified invariant polynomial graph,
not an ambient reduction or a classification of all invariant leaves.
"""
from fractions import Fraction as Q
from .ar06_kernel import need, rat, digest, decode, encode, add, scale, mul, deriv, lie, mono
from .ar07_kernel import value, mons
import re
SCHEMA='drnas.ar08.2'
LEGACY_SCHEMA='drnas.ar08.1'
MAX_DEG=16
MAX_TERMS=4000

def parse(t):
    need(type(t)==dict and set(t)=={'kind','variables','field','initial','max_degree'},'bad task fields')
    X=t['variables']; n=len(X) if type(X)==list else 0
    need(t['kind']=='reduction' and 2<=n<=4 and len(set(X))==n and all(type(x)==str and re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,31}',x) for x in X),'unsupported variables')
    d=t['max_degree'];need(type(d)==int and 1<=d<=4 and len(mons(n,d))<=130,'unsupported search degree')
    need(type(t['field'])==list and len(t['field'])==n and all(type(r)==list and len(r)<=128 for r in t['field']),'bad field')
    need(type(t['initial'])==list and len(t['initial'])==n,'bad initial state')
    return X,[decode(r,n,5) for r in t['field']],[rat(a) for a in t['initial']],d

def bounded(p):
    need(len(p)<=MAX_TERMS and all(sum(e)<=MAX_DEG for e in p),'polynomial budget exceeded')
    return p

def lift(p,i):
    return {e[:i]+(0,)+e[i:]:a for e,a in p.items()}

def substitute(p,i,g):
    """Replace coordinate i with polynomial g in the other coordinates."""
    n=(len(next(iter(p))) if p else len(next(iter(g),()))+1)-1
    power={0:{(0,)*n:Q(1)}};r={}
    for e,a in p.items():
        k=e[i]
        while len(power)<=k:
            j=len(power);power[j]=bounded(mul(power[j-1],g))
        r=bounded(add(r,scale(mul({e[:i]+e[i+1:]:Q(1)},power[k]),a)))
    return r

def compose(p, maps, n):
    r={}
    for e,a in p.items():
        term={(0,)*n:a}
        for j,k in enumerate(e):
            for _ in range(k):term=bounded(mul(term,maps[j]))
        r=bounded(add(r,term))
    return r

def step(X,F,x0,s):
    n=len(X);need(n>=2 and type(s)==dict and set(s)=={'eliminate','graph','cofactor'},'bad stage')
    i=s['eliminate'];need(type(i)==int and 0<=i<n,'bad coordinate')
    g=decode(s['graph'],n-1,MAX_DEG);h=decode(s['cofactor'],n,MAX_DEG)
    H=add(mono(n,i),scale(lift(g,i),-1));Y=X[:i]+X[i+1:];y0=x0[:i]+x0[i+1:]
    need(value(g,y0)==x0[i],'graph does not contain initial state')
    need(lie(H,F)==mul(h,H),'graph Darboux identity fails')
    G=[substitute(f,i,g) for j,f in enumerate(F) if j!=i]
    need(lie(g,G)==substitute(F[i],i,g),'graph tangency fails')
    return Y,G,y0,i,g

def verify(t,c):
    X,F,x0,d=parse(t);original=X[:];n=len(X)
    need(type(c)==dict and c.get('schema') in (SCHEMA,LEGACY_SCHEMA) and c.get('task_sha256')==digest(t),'bad certificate or task binding')
    v2=c['schema']==SCHEMA
    need(set(c)=={'schema','task_sha256','stages','stability'}|({'ambient_instability'} if v2 else set()),'bad certificate fields')
    stages=c['stages'];need(type(stages)==list and 1<=len(stages)<n,'bad stage count')
    maps=[mono(n,j) for j in range(n)];history=[]
    for s in stages:
        old=X;X,F,x0,i,g=step(X,F,x0,s)
        maps=[substitute(p,i,g) for p in maps]
        history.append({'eliminated':old[i],'remaining':X,'graph':encode(g),'type':'FIRST_INTEGRAL_LEVEL' if not s['cofactor'] else 'DARBOUX_INVARIANT_GRAPH'})
    k=len(X);need(all(maps[original.index(name)]==mono(k,i) for i,name in enumerate(X)),'projection inverse fails')
    _,F0,initial,_=parse(t)
    need([value(p,x0) for p in maps]==initial,'reconstruction initial mismatch')
    need(all(lie(p,F)==compose(f,maps,k) for p,f in zip(maps,F0)),'original vector field reconstruction fails')
    result={'claim':'EXACT_INVARIANT_GRAPH_REDUCTION','original_dimension':n,'reduced_dimension':k,'reduced_variables':X,'reduced_field':[encode(f) for f in F],'reduced_initial':[str(a) for a in x0],'reconstruction':[encode(p) for p in maps],'stages':history,'scope':'Invariant polynomial graph through specified initial state; equivalence via projection and reconstruction on common maximal existence intervals; not all ambient states; no minimality claim.','stability':None}
    st=c['stability']
    if st is not None:
        need(type(st)==dict and set(st) in ({'mode','equilibrium'},{'mode','equilibrium','certificate'}),'bad stability fields')
        e=st['equilibrium'];need(type(e)==list and len(e)==k,'bad equilibrium');e=[rat(a) for a in e]
        need(all(value(f,e)==0 for f in F),'not reduced equilibrium')
        if st['mode']=='scalar_sign':
            need(k==1 and set(st)=={'mode','equilibrium'},'scalar mode mismatch')
            from .ar06_kernel import shift
            D=scale(mul(mono(1,0),shift(F[0],e)),-1)
            need(bool(D) and all(a>0 and exp[0]>=2 and exp[0]%2==0 for exp,a in D.items()),'scalar sign proof failed')
            claim='GLOBAL_ASYMPTOTIC_STABILITY'; details={'minus_Vdot_for_V_half_square':encode(D)}
        elif st['mode']=='ar06':
            need(k in (2,3) and set(st)=={'mode','equilibrium','certificate'},'AR06 mode mismatch')
            from .ar06_kernel import verify as verify06
            task={'kind':'lyapunov','variables':X,'field':[encode(f) for f in F],'equilibrium':[str(a) for a in e]}
            details=verify06(task,st['certificate']);claim=details['claim']
        else:raise ValueError('unknown stability mode')
        result['stability']={'claim':claim,'scope':'RELATIVE_TO_CERTIFIED_INVARIANT_GRAPH_ONLY','reduced_equilibrium':[str(a) for a in e],'original_equilibrium':[str(value(p,e)) for p in maps],'details':details}
    if v2:
        result['ambient_stability']={'claim':'UNKNOWN','scope':'Original full state space; absence of a witness is not a stability proof.'}
        a=c['ambient_instability']
        if a is not None:
            need(st is not None and type(a)==dict and set(a)=={'eigenvalue','eigenvector'},'ambient witness fields')
            lam=rat(a['eigenvalue']);need(lam>0,'positive real eigenvalue required')
            w=a['eigenvector'];need(type(w)==list and len(w)==n,'bad eigenvector');w=list(map(rat,w));need(any(w),'zero eigenvector')
            ep=[value(p,e) for p in maps];need(all(value(f,ep)==0 for f in F0),'not ambient equilibrium')
            need(all(sum(value(deriv(f,j),ep)*w[j] for j in range(n))==lam*w[i] for i,f in enumerate(F0)),'ambient eigenpair fails')
            result['ambient_stability']={'claim':'UNSTABLE','scope':'Original full state space at the reconstructed equilibrium; positive real Jacobian eigenvalue proves Lyapunov instability.','equilibrium':[str(v) for v in ep],'eigenvalue':str(lam),'eigenvector':[str(v) for v in w]}
    return result

def audit(t,r):
    need(type(r)==dict and set(r)=={'status','certificate','verified','trace'} and r['status']=='VERIFIED','bad report')
    v=verify(t,r['certificate']);need(v==r['verified'],'report mismatch');return v
