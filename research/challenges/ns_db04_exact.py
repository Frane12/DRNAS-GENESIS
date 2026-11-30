#!/usr/bin/env python3
"""Exact all-mode rational envelope for finite Duhamel reference, NS-DB04."""
from fractions import Fraction as F
from collections import defaultdict
from math import isqrt
import argparse,json
from pathlib import Path
D=10**12
ZERO=(F(0),)*3

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def merge(a,b):return {k:v for k in a.keys()|b.keys() if any(v:=add(a.get(k,ZERO),b.get(k,ZERO)))}
def check(a):
    for k,v in a.items():
        assert any(k) and dot(k,v)==0
        assert a[tuple(-x for x in k)]==tuple(-x for x in v)
def bilinear(a,b):
    n=defaultdict(lambda:[F(0)]*3)
    for p,c in a.items():
        for q,d in b.items():
            cqd=dot(c,q)
            if not cqd:continue
            k=add(p,q)
            for j in range(3):n[k][j]+=cqd*d[j]
    out={}
    for k,c in n.items():
        if not any(k):
            assert not any(c)
            continue
        z=dot(k,c)/dot(k,k)
        v=tuple(x-z*y for x,y in zip(c,k))
        if any(v):out[k]=v
    check(out)
    return out

def sym(a,b,same):
    x=bilinear(a,b)
    return x if same else merge(x,bilinear(b,a))
def split(a):
    groups=defaultdict(dict)
    for k,v in a.items():groups[dot(k,k)][k]=v
    return sorted(groups.items())
def sqrt_up(x):
    x=F(x);assert x>=0
    n=isqrt(x.numerator*D*D//x.denominator)
    if n*n*x.denominator<x.numerator*D*D:n+=1
    assert F(n,D)**2>=x
    return F(n,D)
def norm(a,s):
    return sum(sqrt_up(dot(v,v)*F(dot(k,k))**s) for k,v in a.items())

def construct(order):
    U={}
    for j,k in enumerate(((0,0,1),(1,0,0),(0,1,0))):
        for s in (-1,1):
            v=list(ZERO);v[j]=F(-s,2);U[tuple(s*x for x in k)]=tuple(v)
    check(U)
    terms=[dict(order=1,lam=1,pair=None,field=U)]
    for m in range(2,order+1):
        for i in range(len(terms)):
            a=terms[i]
            for j in range(i,len(terms)):
                b=terms[j]
                if a['order']+b['order']!=m:continue
                for lam,field in split(sym(a['field'],b['field'],i==j)):
                    terms.append(dict(order=m,lam=lam,pair=(i,j),field=field))
    for a in terms:
        assert all(dot(k,k)==a['lam'] for k in a['field'])
        a['X0']=norm(a['field'],0);a['Xm']=norm(a['field'],-1)
    residual=[]
    for i,a in enumerate(terms):
        for j in range(i,len(terms)):
            b=terms[j]
            if a['order']+b['order']<=order:continue
            field=sym(a['field'],b['field'],i==j)
            if field:residual.append((i,j,norm(field,-1)))
    return terms,residual

def float_probe(terms,residual,r,h=.001,T=3):
    fs=[r]+[0.]*(len(terms)-1);y=0.;best=(3*r,0,0)
    for k in range(round(T/h)):
        sup=[];end=[]
        for i,a in enumerate(terms):
            p=a['pair'];f=0 if p is None else sup[p[0]]*sup[p[1]]
            sup.append(fs[i]+h*f);end.append(fs[i]/(1+h*a['lam'])+h*f)
        V=sum(f*float(a['X0']) for f,a in zip(sup,terms));R=sum(sup[i]*sup[j]*float(c) for i,j,c in residual)
        cap=y+.01;d=1-cap/2
        if d<=0:break
        q=V*V/(4*d)
        if h*q>=1:break
        Y=(y+h*R)/(1-h*q)
        if Y>=cap:break
        y=Y;fs=end
        x=sum(f*float(a['Xm']) for f,a in zip(fs,terms))+y
        if x<best[0]:best=(x,(k+1)*h,y)
    return best

def exact(terms,residual,r,steps,h=F(1,1000)):
    def up(x):return F(-((-x.numerator*D)//x.denominator),D)
    fs=[r]+[F(0)]*(len(terms)-1);y=F(0);trace=[];maxcap=F(0)
    for k in range(steps):
        sup=[];end=[]
        for i,a in enumerate(terms):
            p=a['pair'];f=F(0) if p is None else up(sup[p[0]]*sup[p[1]])
            sup.append(up(fs[i]+h*f));end.append(up(fs[i]/(1+h*a['lam'])+h*f))
        V=up(sum(f*a['X0'] for f,a in zip(sup,terms)));R=up(sum(sup[i]*sup[j]*c for i,j,c in residual))
        cap=y+F(1,100);d=1-cap/2
        if d<=0:return dict(status='BOUND_INCONCLUSIVE',step=k)
        q=V*V/(4*d)
        if h*q>=1:return dict(status='BOUND_INCONCLUSIVE',step=k)
        Y=up((y+h*R)/(1-h*q))
        if Y>=cap:return dict(status='BOUND_INCONCLUSIVE',step=k)
        assert Y>=y and (Y-y)/h>=q*Y+R and cap<2
        maxcap=max(maxcap,cap);y=Y;fs=end
        x=up(sum(f*a['Xm'] for f,a in zip(fs,terms))+y)
        trace.append(dict(step=k+1,Xminus_upper=str(x),error_upper=str(y),cap=str(cap),V=str(V),R=str(R),scalar_endpoint_upper=[str(f) for f in fs]))
    return dict(status='STRICT_ENTRY' if x<2 else 'BOUND_INCONCLUSIVE',a_over_nu=str(r),dimensionless_time=str(steps*h),Xminus_upper=str(x),Xminus_decimal=float(x),error_upper=str(y),maxcap=str(maxcap),margin=str(2-x),trace=trace)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--probe',action='store_true');p.add_argument('--order',type=int,default=4);p.add_argument('--ratio',default='6/5');p.add_argument('--steps',type=int,default=2000);p.add_argument('--out',type=Path,default=Path('ns_db04_exact.json'));a=p.parse_args()
    terms,residual=construct(a.order)
    print('TERMS',[(t['order'],t['lam'],t['pair'],len(t['field'])) for t in terms], 'RESIDUAL',len(residual),flush=True)
    if a.probe:
        for r in [1.08,1.1,1.15,1.2,1.25,1.3,1.35,1.4,1.5,1.6,1.8,2]:print(r,float_probe(terms,residual,r),flush=True)
    else:
        r=exact(terms,residual,F(a.ratio),a.steps)
        report=dict(order=a.order,terms=[{k:(str(v) if isinstance(v,F) else v) for k,v in t.items() if k!='field'}|{'modes':len(t['field'])} for t in terms],residual_pairs=len(residual),result=r,universal_regularity='UNKNOWN',registered_nhc_certificate=False,novelty='NOT_ASSESSED')
        a.out.write_text(json.dumps(report,indent=2));print('NS_DB04_EXACT',json.dumps({k:v for k,v in r.items() if k!='trace'}),flush=True)
        if r['status']!='STRICT_ENTRY':raise SystemExit(2)
