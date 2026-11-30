#!/usr/bin/env python3
"""NS-DB05: signed interval Fourier sums within each homogeneous degree."""
from fractions import Fraction as F
from math import isqrt, factorial
from pathlib import Path
import argparse,json
import numpy as np
from scipy.sparse import csr_matrix
from ns_db04_exact import construct,sym,dot
S=10**9; C=10**7; DEN=S*C; LIMIT=2**63-1

def floor(x,d):return x.numerator*d//x.denominator
def ceil(x,d):return -floor(-x,d)
def cdiv(a,b):return -(-a//b)
def sqrtceil(q,k=1):
    n=isqrt(q//k)
    return n+(n*n*k<q)

class Signed:
    def __init__(self,fields):
        keys=sorted({(degree,k) for degree,f in fields for k in f})
        idx={key:i for i,key in enumerate(keys)}
        self.degrees=[d for d,k in keys];self.k2=[dot(k,k) for d,k in keys]
        shape=(3*len(keys),len(fields)); matrices=[([],[],[]) for _ in range(4)]
        row_abs=[0]*shape[0]
        for j,(d,f) in enumerate(fields):
            for k,v in f.items():
                for l,c in enumerate(v):
                    if not c:continue
                    i=3*idx[d,k]+l;lo,hi=floor(c,C),ceil(c,C)
                    row_abs[i]+=max(abs(lo),abs(hi))
                    for m,x in [(0,lo),(1,hi)] if c>0 else [(2,lo),(3,hi)]:
                        if x:
                            matrices[m][0].append(i);matrices[m][1].append(j);matrices[m][2].append(x)
        self.row_abs=max(row_abs,default=0)
        assert self.row_abs<=LIMIT
        self.mat=[csr_matrix((np.array(v,dtype=np.int64),(i,j)),shape=shape,dtype=np.int64) for i,j,v in matrices]
        self.n=len(keys)
    def bounds(self,lo,hi,weighted):
        assert len(lo)==len(hi)==self.mat[0].shape[1]
        assert all(0<=a<=b for a,b in zip(lo,hi))
        assert max(hi,default=0)<=LIMIT and self.row_abs*max(hi,default=0)<=LIMIT
        l=np.array(lo,dtype=np.int64);u=np.array(hi,dtype=np.int64)
        L=self.mat[0]@l+self.mat[2]@u; H=self.mat[1]@u+self.mat[3]@l
        assert np.all(L<=H)
        A=np.maximum(abs(L),abs(H)).reshape(-1,3).tolist()
        totals={}
        for d,k,v in zip(self.degrees,self.k2,A):
            q=sum(x*x for x in v);n=sqrtceil(q,k if weighted else 1)
            totals[d]=totals.get(d,0)+n
        return totals

def scalar_kernel(lam,h):
    x=lam*h;assert 0<x<=1
    p=[(-x)**i/F(factorial(i)) for i in range(8)]
    el=sum(p);eu=sum(p[:-1]);assert 0<el<=eu<=1
    return floor(el,S),ceil(eu,S),floor((1-eu)/lam,S),ceil((1-el)/lam,S)

def scalar_step(terms,kernels,L,U):
    lo=[];hi=[];endlo=[];endhi=[]
    for i,t in enumerate(terms):
        p=t['pair'];fl=0 if p is None else lo[p[0]]*lo[p[1]]//S;fu=0 if p is None else cdiv(hi[p[0]]*hi[p[1]],S)
        el,eu,il,iu=kernels[i]
        a=(el*L[i]+il*fl)//S;b=cdiv(eu*U[i]+iu*fu,S)
        assert 0<=a<=b
        endlo.append(a);endhi.append(b);lo.append(min(L[i],a));hi.append(max(U[i],b))
    return lo,hi,endlo,endhi

def precompute(order,steps,h):
    terms,_=construct(order);fields=[(t['order'],t['field']) for t in terms]
    residual=[];pairs=[]
    for i,a in enumerate(terms):
        for j in range(i,len(terms)):
            b=terms[j];d=a['order']+b['order']
            if d<=order:continue
            f=sym(a['field'],b['field'],i==j)
            if f:residual.append((d,f));pairs.append((i,j))
    V=Signed(fields);R=Signed(residual);kernels=[scalar_kernel(t['lam'],h) for t in terms]
    L=[S]+[0]*(len(terms)-1);U=L[:];data=[]
    for k in range(steps):
        lo,hi,L,U=scalar_step(terms,kernels,L,U)
        rl=[lo[i]*lo[j]//S for i,j in pairs];ru=[cdiv(hi[i]*hi[j],S) for i,j in pairs]
        data.append((V.bounds(lo,hi,False),R.bounds(rl,ru,True),V.bounds(L,U,True)))
    return data,dict(groups=len(terms),pairs=len(pairs),reference_degree_modes=V.n,residual_degree_modes=R.n,coefficient_scale=C,scalar_scale=S)

def exact(data,r,h):
    powers={d:r**d for d in range(1,1+max(max(R,default=1) for _,R,_ in data))}
    def bound(m):return F(sum(ceil(F(n,DEN)*powers[d],S) for d,n in m.items()),S)
    y=F(0);trace=[];best=None
    for k,(vs,rs,xs) in enumerate(data):
        V=bound(vs);R=bound(rs);cap=y+F(1,100);d=1-cap/2
        if d<=0:break
        q=V*V/(4*d)
        if h*q>=1:break
        Y=F(ceil((y+h*R)/(1-h*q),S),S)
        if Y>=cap:break
        assert Y>=y and (Y-y)/h>=q*Y+R and cap<2
        y=Y;x=bound(xs)+y
        row=dict(step=k+1,t=str((k+1)*h),Xminus_upper=str(x),error_upper=str(y),V=str(V),R=str(R),cap=str(cap))
        trace.append(row)
        if best is None or x<F(best['Xminus_upper']):best=row
    return dict(status='STRICT_ENTRY' if best and F(best['Xminus_upper'])<2 else 'BOUND_INCONCLUSIVE',ratio=str(r),best=best,steps_completed=len(trace),trace=trace)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--order',type=int,default=5);p.add_argument('--steps',type=int,default=1500);p.add_argument('--h',default='1/500');p.add_argument('--ratios',default='7/5,3/2,8/5,17/10,9/5,2');p.add_argument('--out',type=Path,default=Path('ns_db05_signed.json'));a=p.parse_args();h=F(a.h)
    data,meta=precompute(a.order,a.steps,h);print('NS_DB05_STRUCTURE',json.dumps(meta),flush=True)
    rows=[exact(data,F(r),h) for r in a.ratios.split(',')]
    for r in rows:print('NS_DB05_EXACT',json.dumps({k:v for k,v in r.items() if k!='trace'}),flush=True)
    a.out.write_text(json.dumps(dict(meta=meta,rows=rows,universal_regularity='UNKNOWN',registered_nhc_certificate=False,novelty='NOT_ASSESSED'),indent=2))
