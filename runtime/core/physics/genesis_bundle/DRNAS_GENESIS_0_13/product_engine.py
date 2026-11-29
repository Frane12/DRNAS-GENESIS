"""Construct weight-filtered exact invariant basis, or counterexample coefficient."""
from product_domain import *
from sympy import Matrix, Rational
from nhc import digest,strict_json
import argparse,json
from collections import defaultdict

def transitions(f,g,k):
    n,i,j=g;cs=components(f);a,b=cs[k]
    if n==0:return [(k,f['q'])] if f['q'] else []
    rep=f['su3' if n==3 else 'su2'];axis=0 if n==3 else 1;z=(a,b)[axis]
    if not rep:return []
    if i==j:
        c=rep*(int(z==i)-int(z==i+1));return [(k,c)] if c else []
    if rep==-1:i,j=j,i
    if z!=i:return [] # variation of component i = component j
    coords=[a,b];coords[axis]=j;return [(cs.index(tuple(coords)),rep)]

def column(fs,m,g,idx):
    out=defaultdict(int)
    for h,arr in enumerate(m):
        for k,z in enumerate(arr):
            for dest,c in transitions(fs[h],g,z):
                x=list(m);y=list(arr);y[k]=dest;x[h]=tuple(sorted(y));out[idx[tuple(x)]]+=c
    return {k:v for k,v in out.items() if v}

def generate(t,budget=2000):
    p=parse(t);base={'task_sha256':digest(t)}
    if t['mode']=='higgs':
        m,l=p;r=max(Q(0),-m/(2*l));return {**base,'status':'HIGGS_POTENTIAL_MINIMUM','radius_squared':str(r),'minimum':str(m*r+l*r*r),'hessian':list(map(str,([m]*4 if m>=0 else [Q(0)]*3+[-2*m]))),'unbroken_ew_dimension':4 if not r else 1}
    fs,ds=p;ms=monomials(fs,ds);N=len(ms);idx={m:i for i,m in enumerate(ms)};gs=generators()
    if N>budget:return None
    if t['mode']=='check':
        v=vec(t['candidate'],N);req(any(v))
        for gi,g in enumerate(gs):
            out=defaultdict(Q)
            for m,c in zip(ms,v):
                if c:
                    for k,w in column(fs,m,g,idx).items():out[k]+=w*c
            for k,w in sorted(out.items()):
                if w:return {**base,'status':'GAUGE_POLYNOMIAL_REFUTED','witness':[gi,k,str(w)]}
        return {**base,'status':'GAUGE_POLYNOMIAL_INVARIANT'}
    diagonal=[g for g in gs if g[1]==g[2]]
    active=[i for i,m in enumerate(ms) if not any(column(fs,m,g,idx) for g in diagonal)]
    rows={}
    for j,i in enumerate(active):
        for gi,g in enumerate(gs):
            if g in diagonal:continue
            for k,w in column(fs,ms[i],g,idx).items():rows.setdefault((gi,k),[0]*len(active))[j]=w
    mat=Matrix(list(rows.values())) if rows else Matrix.zeros(0,len(active))
    basis=[]
    for z in mat.nullspace():
        v=['0']*N
        for i,x in zip(active,z):v[i]=str(x)
        basis.append(v)
    return {**base,'status':'GAUGE_SECTOR_BASIS','basis':basis,'nullity':len(basis)}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:
        with open(a.task,'rb') as f:t=strict_json(f.read())
        print(json.dumps(generate(t,a.budget) or {'status':'UNKNOWN'}))
    except (ValueError,TypeError,KeyError,ArithmeticError):print('{"status":"UNKNOWN"}')
