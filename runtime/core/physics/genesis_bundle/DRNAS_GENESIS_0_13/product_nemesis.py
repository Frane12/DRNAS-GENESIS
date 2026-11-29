"""Symbolic coefficient witness search, separate from sparse generator/auditor."""
import time
from product_domain import *
from nhc import digest
from sympy import Matrix,eye,zeros,kronecker_product,symbols,Rational,Poly,expand

def challenge(t,seconds,budget):
    if t.get('mode')!='check':return None,'NOT_APPLICABLE',0
    end=time.monotonic()+seconds;count=0
    try:
        fs,ds=parse(t);ms=monomials(fs,ds);v=vec(t['candidate'],len(ms));req(any(v))
        if len(ms)>budget:return None,'BUDGET_EXHAUSTED',0
        xs=symbols('x:'+str(sum(ds)));off=0;blocks=[]
        for d in ds:blocks.append(Matrix(xs[off:off+d]));off+=d
        def term(m):return prod(blocks[i][k] for i,a in enumerate(m) for k in a)
        p=sum(Rational(str(c))*term(m) for m,c in zip(ms,v) if c)
        deriv=[Matrix([p.diff(x) for x in b]) for b in blocks]
        mon_idx={Poly(term(m),*xs).monoms()[0]:i for i,m in enumerate(ms)}
        for gi,(n,i,j) in enumerate(generators()):
            if time.monotonic()>=end:return None,'BUDGET_EXHAUSTED',count
            R=0
            for f,b,d in zip(fs,blocks,deriv):
                if not n:T=f['q']*eye(len(b))
                else:
                    rep=f['su3' if n==3 else 'su2'];a=3 if f['su3'] else 1;k=2 if f['su2'] else 1
                    if not rep:continue
                    T=zeros(n);T[i,j]=1
                    if i==j:T[i+1,i+1]=-1
                    if rep<0:T=-T.T
                    T=kronecker_product(T,eye(k)) if n==3 else kronecker_product(eye(a),T)
                R+=(d.T*T*b)[0]
            count+=1
            for exponent,c in Poly(expand(R),*xs).terms():
                if c:return {'task_sha256':digest(t),'status':'GAUGE_POLYNOMIAL_REFUTED','witness':[gi,mon_idx[exponent],str(c)]},'WITNESS_CANDIDATE',count
        return None,'NO_WITNESS_FOUND',count
    except (ValueError,TypeError,KeyError,ArithmeticError):return None,'INVALID_TASK',count
