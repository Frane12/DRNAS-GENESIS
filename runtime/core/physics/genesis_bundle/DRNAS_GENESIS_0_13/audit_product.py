"""Separate full polynomial Lie-derivative audit, no generator import.
No weight prefilter; checks the entire declared multihomogeneous sector.
"""
from product_domain import *
from sympy import Matrix, Rational, zeros, symbols, Poly, hessian, expand
from collections import defaultdict,Counter
from functools import lru_cache

def repmat(f,g):
    n,i,j=g;cs=components(f);d=len(cs);M=zeros(d,d)
    if not n:return f['q']*Matrix.eye(d)
    a=f['su3' if n==3 else 'su2']
    if not a:return M
    T=zeros(n,n);T[i,j]=1
    if i==j:T[i+1,i+1]=-1
    if a==-1:T=-T.T
    ax=0 if n==3 else 1
    for r,x in enumerate(cs):
        for s,y in enumerate(cs):
            if x[1-ax]==y[1-ax]:M[r,s]=T[x[ax],y[ax]]
    return M

@lru_cache(maxsize=128)
def full_matrix(key):
    fs=[dict(zip(('name','su3','su2','q','power'),f)) for f in key];ds=[len(components(f)) for f in fs];ms=monomials(fs,ds);N=len(ms)
    # exponent vectors, independent implementation of product rule via multiplicities
    offsets=[sum(ds[:i]) for i in range(len(ds))];exps=[]
    for m in ms:
        e=[0]*sum(ds)
        for off,a in zip(offsets,m):
            for j in a:e[off+j]+=1
        exps.append(tuple(e))
    idx={e:i for i,e in enumerate(exps)};rows={}
    for gi,g in enumerate(generators()):
        for f,off,d in zip(fs,offsets,ds):
            T=repmat(f,g)
            pairs=[(off+i,off+j,int(T[i,j])) for i in range(d) for j in range(d) if T[i,j]]
            for c,e in enumerate(exps):
                for i,j,w in pairs:
                    if e[i]:
                        a=list(e);a[i]-=1;a[j]+=1;k=idx[tuple(a)];rows.setdefault((gi,k),[0]*N)[c]+=e[i]*w
    keys=sorted(k for k,v in rows.items() if any(v));A=Matrix([rows[k] for k in keys]) if keys else zeros(0,N)
    return N,keys,A

def verify(t,c):
    p=parse(t);status=c['status']
    if t['mode']=='higgs':
        req(status=='HIGGS_POTENTIAL_MINIMUM');m,l=p;r=rat(c['radius_squared']);V=rat(c['minimum']);req(r>=0 and l>0)
        x=symbols('x',real=True);m,l,r,V=map(lambda a:Rational(str(a)),(m,l,r,V))
        # Exact certificate of global lower bound over x=H†H>=0.
        if r==0:req(m>=0 and V==0)
        else:req(m<0 and expand(m*x+l*x*x-V-l*(x-r)**2)==0)
        req(V==m*r+l*r*r)
        # Hessian at representative H=(0,sqrt(r)) in canonical real coordinates.
        z=symbols('z:4',real=True);R=sum(a*a for a in z)/2
        H=hessian(m*R+l*R*R,z).subs({z[0]:0,z[1]:0,z[2]:0,z[3]:(2*r)**Rational(1,2)})
        req(sorted(vec(c['hessian'],4))==sorted(Q(str(v)) for v,mult in H.eigenvals().items() for _ in range(mult)))
        # rank of infinitesimal action on nonzero representative, U1 generator Y=1/2.
        from sympy import I
        T=[Matrix([[0,1],[1,0]])/2,Matrix([[0,-I],[I,0]])/2,Matrix([[1,0],[0,-1]])/2,Matrix.eye(2)/2];v=Matrix([0,1]);M=Matrix.hstack(*(I*A*v for A in T));real=M.col_join(M.conjugate());rank=real.rank() if r else 0
        req(type(c['unbroken_ew_dimension']) is int and c['unbroken_ew_dimension']==4-rank)
        return True
    fs,ds=p;key=tuple(tuple(f[k] for k in ('name','su3','su2','q','power')) for f in fs);N,keys,A=full_matrix(key)
    def vector(v):return Matrix([Rational(str(x)) for x in vec(v,N)])
    if t['mode']=='sector':
        req(status=='GAUGE_SECTOR_BASIS' and type(c['basis']) is list and type(c['nullity']) is int and 0<=c['nullity']<=N and len(c['basis'])==c['nullity'])
        B=Matrix.hstack(*(vector(v) for v in c['basis'])) if c['basis'] else zeros(N,0)
        return A*B==zeros(A.rows,B.cols) and B.rank()==B.cols and A.rank()+B.cols==N
    v=vector(t['candidate']);req(any(v));res=A*v
    if status=='GAUGE_POLYNOMIAL_INVARIANT':return not any(res)
    req(status=='GAUGE_POLYNOMIAL_REFUTED' and type(c['witness']) is list and len(c['witness'])==3)
    i,k,z=c['witness'];req(type(i) is int and type(k) is int and (i,k) in keys);z=Rational(str(rat(z)));return bool(z and res[keys.index((i,k))]==z)
