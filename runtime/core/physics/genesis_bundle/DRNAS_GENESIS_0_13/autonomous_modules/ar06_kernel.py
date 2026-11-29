"""AR06 independent rational polynomial proof checker; stdlib only."""
from fractions import Fraction as Q
import json, hashlib, re, math

SCHEMA='drnas.ar06.2'
def need(b, m='invalid proof'):
    if not b: raise ValueError(m)
def rat(x):
    need(type(x) in (int,str) and re.fullmatch(r'-?\d{1,100}(?:/[1-9]\d{0,99})?',str(x)), 'rational required')
    return Q(x)
def digest(t): return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def add(a,b):
    r=a.copy()
    for e,c in b.items():
        r[e]=r.get(e,0)+c
        if not r[e]: del r[e]
    return r
def scale(a,c): return {e:v*c for e,v in a.items() if v*c}
def mul(a,b):
    r={}
    for e,c in a.items():
        for f,d in b.items():
            g=tuple(x+y for x,y in zip(e,f)); r[g]=r.get(g,0)+c*d
    return {e:c for e,c in r.items() if c}
def mono(n,i,k=1): return {tuple(k if j==i else 0 for j in range(n)):Q(1)}
def deriv(p,i):
    return {tuple(k-(j==i) for j,k in enumerate(e)):v*e[i] for e,v in p.items() if e[i]}
def lie(p,F):
    r={}
    for i,f in enumerate(F):r=add(r,mul(deriv(p,i),f))
    return r
def decode(rows,n,degree=32):
    need(type(rows)==list and len(rows)<=4000,'bad polynomial rows');r={}
    for row in rows:
        need(type(row)==list and len(row)==2,'bad term'); c,e=row
        need(type(e)==list and len(e)==n and all(type(k)==int and k>=0 for k in e) and sum(e)<=degree,'bad exponents')
        r=add(r,{tuple(e):rat(c)})
    return r
def encode(p):return [[str(c),list(e)] for e,c in sorted(p.items()) if c]
def shift(p,c):
    n=len(c);out={}
    from itertools import product
    for e,v in p.items():
        for k in product(*(range(a+1) for a in e)):
            w=v
            for i in range(n):w*=math.comb(e[i],k[i])*c[i]**(e[i]-k[i])
            if w:out=add(out,{k:w})
    return out
def parse(t):
    need(type(t)==dict and set(t) in ({'kind','variables','field'},{'kind','variables','field','equilibrium'}),'bad task fields')
    names=t['variables'];need(t['kind']=='lyapunov' and type(names)==list and len(names) in (2,3) and all(type(x)==str and re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,31}',x) for x in names) and len(set(names))==len(names),'bad names')
    n=len(names);center=t.get('equilibrium',[0]*n);need(type(center)==list and len(center)==n,'bad center');center=list(map(rat,center))
    need(type(t['field'])==list and len(t['field'])==n and all(type(r)==list and len(r)<=128 for r in t['field']),'bad field')
    F=[shift(decode(r,n,7),center) for r in t['field']]
    need(all(not f.get((0,)*n) for f in F),'not an equilibrium')
    return n,F

def squares(rows,n):
    need(type(rows)==list and len(rows)<=100,'bad squares');s={};f=[]
    for row in rows:
        need(type(row)==list and len(row)==2,'bad square');w=rat(row[0]);p=decode(row[1],n,12)
        need(w>0 and bool(p) and (0,)*n not in p,'square weight or constant invalid');s=add(s,scale(mul(p,p),w));f.append(p)
    return s,f

def lower(rows,n):
    need(type(rows)==list and len(rows)==n,'bad lower bound');r={}
    for i,row in enumerate(rows):
        need(type(row)==list and len(row)==2,'bad lower term');w=rat(row[0]);k=row[1]
        need(w>0 and type(k)==int and 1<=k<=6,'bad lower term');r=add(r,scale(mono(n,i,2*k),w))
    return r

def verify(task,c):
    n,F=parse(task);need(type(c)==dict and c.get('schema') in (SCHEMA,'drnas.ar06.1') and c.get('task_sha256')==digest(task),'wrong task/schema')
    common={'schema','task_sha256','mode'};mode=c.get('mode')
    if mode=='axis_instability':
        need(set(c)==common|{'axis'},'unexpected fields');i=c['axis'];need(type(i)==int and 0<=i<n,'bad axis')
        axis=lambda f:{e[i]:v for e,v in f.items() if all(k==0 for j,k in enumerate(e) if j!=i)}
        need(all(not axis(f) for j,f in enumerate(F) if j!=i),'axis not invariant')
        p=axis(F[i]);need(bool(p) and min(p)>=1 and p[min(p)]>0,'not outward')
        return {'claim':'UNSTABLE','scope':'invariant positive ray near equilibrium'}
    base=common|{'V_lower','V_squares'}
    L=lower(c.get('V_lower'),n);W,_=squares(c.get('V_squares'),n);V=add(L,W);D=scale(lie(V,F),-1)
    if mode=='local':
        need(set(c)==base|{'radius'},'unexpected fields');need(all(sum(e)==2 for e in V),'V not quadratic');r=rat(c['radius']);need(0<r<=1,'bad radius')
        I={};
        for i in range(n):I=add(I,mono(n,i,2))
        R=add(D,scale(I,-1));need(all(sum(e)>=3 for e in R),'quadratic derivative not identity')
        b=sum(abs(v)*r**(sum(e)-2) for e,v in R.items());need(b<=Q(1,2),'unsafe remainder bound')
        alpha=min(rat(x[0]) for x in c['V_lower']);return {'claim':'LOCAL_ASYMPTOTIC_STABILITY','scope':'invariant Lyapunov sublevel','radius':str(r),'sublevel':str(alpha*r*r),'remainder_bound':str(b),'V':encode(V),'minus_Vdot':encode(D)}
    need(mode in ('global_strict','global_lasalle','stable'), 'unknown mode')
    need(set(c)==base|{'D_squares'}|({'lie_depth','identities'} if mode=='global_lasalle' else set()),'unexpected fields')
    ds,fs=squares(c['D_squares'],n);need(ds==D,'derivative identity fails')
    if mode=='global_strict':
        for i in range(n):
            need(any(len(p)==1 and next(iter(p))[i]>0 and sum(next(iter(p)))==next(iter(p))[i] for p in fs),'strict dissipation not established')
        claim='GLOBAL_ASYMPTOTIC_STABILITY'
    elif mode=='global_lasalle':
        d=c['lie_depth'];need(type(d)==int and 0<=d<=3 and bool(fs) and len(fs)<=30,'bad Lie depth')
        gs=[]
        for p in fs:
            for j in range(d+1):
                gs.append(p)
                if j<d:p=lie(p,F)
        ids=c['identities'];need(type(ids)==list and len(ids)==n,'missing axis identities')
        for i,ident in enumerate(ids):
            need(type(ident)==dict and (set(ident)=={'power','multipliers'} or c['schema']==SCHEMA and set(ident)=={'power','multipliers','positive_factor'}),'bad identity');k=ident['power'];ms=ident['multipliers']
            need(type(k)==int and 1<=k<=12 and type(ms)==list and len(ms)==len(gs),'bad identity size');z={}
            for m,g in zip(ms,gs):z=add(z,mul(decode(m,n,4),g))
            target=mono(n,i,k)
            if 'positive_factor' in ident:
                fac=decode(ident['positive_factor'],n,12)
                need(fac.get((0,)*n,0)>0 and all(v>0 and all(a%2==0 for a in e) for e,v in fac.items()),'factor not certified strictly positive')
                target=mul(target,fac)
            need(z==target,'invariance identity fails')
        claim='GLOBAL_ASYMPTOTIC_STABILITY'
    else:claim='LYAPUNOV_STABLE_NOT_ATTRACTING' if not D else 'LYAPUNOV_STABLE'
    return {'claim':claim,'scope':'all initial states in R^n for the given autonomous polynomial ODE','V':encode(V),'minus_Vdot':encode(D)}

def audit(task,report):
    need(type(report)==dict and set(report)=={'status','certificate','verified','trace'},'invalid report fields')
    p=verify(task,report['certificate']);need(report['status']=='VERIFIED' and report['verified']==p,'report claim mismatch');return p
