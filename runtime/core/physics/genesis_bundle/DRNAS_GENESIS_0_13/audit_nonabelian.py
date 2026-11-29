"""Exact polynomial coefficient audit, distinct from the sampled linear fit.
Uses sparse complex rational polynomials, with arbitrary independent real first jets
and epsilon jets. Direct matrix multiplication, no generator/sample import.
"""
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.domains import QQ_I
from sympy import Rational
from nonabelian_domain import parse,basis,vector
from invariant_domain import require,rat

@lru_cache(maxsize=8)
def identities(n,g):
    d=n*n-1;R,*z=ring(','.join('z'+str(i) for i in range(8*d+int(g is None))),QQ_I)
    def mat(v):
        T=basis(n)
        return [[sum((QQ_I(*M[i][j])*c for M,c in zip(T,v) if M[i][j]!=(0,0)),R.zero) for j in range(n)] for i in range(n)]
    def mm(X,Y):return [[sum((X[i][k]*Y[k][j] for k in range(n)),R.zero) for j in range(n)] for i in range(n)]
    def plus(X,Y):return [[X[i][j]+Y[i][j] for j in range(n)] for i in range(n)]
    def times(k,X):return [[k*v for v in row] for row in X]
    def minus(X,Y):return plus(X,times(-1,Y))
    def comm(X,Y):return minus(mm(X,Y),mm(Y,X))
    def trace(X):return sum((X[i][i] for i in range(n)),R.zero)
    def inner(X,Y):return -trace(mm(X,Y))
    A,B,P,Q,E,T,X,M=[mat(z[i*d:(i+1)*d]) for i in range(8)]
    g=z[-1] if g is None else QQ_I.convert(Rational(str(g)))
    # Explicitly expand the adjoint-covariance residuals. The commutator's
    # variation is computed via the product rule, not using sampled rows.
    dA=plus(T,times(g,comm(A,E)));dB=plus(X,times(g,comm(B,E)))
    dP=plus(M,times(g,plus(comm(P,E),comm(B,T))))
    dQ=plus(M,times(g,plus(comm(Q,E),comm(A,X))))
    C=comm(A,B)
    dC=minus(plus(mm(dA,B),mm(A,dB)),plus(mm(dB,A),mm(B,dA)))
    V=[P,Q,C];dV=[dP,dQ,dC]
    F=[minus(dv,times(g,comm(v,E))) for v,dv in zip(V,dV)]
    rows=[]
    for i in range(n):
        for j in range(n):
            for part in ('x','y'):
                rows.append([R.from_dict({m:QQ_I(getattr(v[i][j][m],part),0) for m in v[i][j] if getattr(v[i][j][m],part)}) for v in F])
    # Variation of each symmetric quadratic contraction, through the product rule.
    s=[inner(dV[i],V[j])+inner(V[i],dV[j]) for i,j in ((0,0),(0,1),(1,1),(0,2),(1,2),(2,2))]
    require(all(not c.y for p in s for c in p.values()))
    return R,rows,s

def exact_rank(blocks,width):
    # Independent coefficient elimination (not a point-sampled rank).
    from fractions import Fraction as Q
    pivots={}
    for arr in blocks:
        for mon in set().union(*(set(p) for p in arr)):
            v=[Q(str(p.get(mon,p.ring.domain.zero).x)) for p in arr]
            for k,u in sorted(pivots.items()):
                if v[k]:v=[x-v[k]*y for x,y in zip(v,u)]
            k=next((i for i,x in enumerate(v) if x),None)
            if k is not None:
                lead=v[k];pivots[k]=[x/lead for x in v]
                if len(pivots)==width:return width
    return len(pivots)

def verify(t,c):
    n,g,f,a=parse(t)
    if g is None:
        require(c['status']=='YM_FAMILY_CERTIFIED')
        cf=[vector(row,3) for row in c['tensor_family']];ca=[vector(row,3) for row in c['action_family']]
        require(len(cf)==3 and len(ca)==6 and cf[0]==[1,0,0] and ca[0]==[rat('1/2'),0,0])
        R,rows,s=identities(n,None);G=R.gens[-1]
        def lift(p):return sum((QQ_I.convert(Rational(str(v)))*G**i for i,v in enumerate(p)),R.zero)
        F=list(map(lift,cf));A=list(map(lift,ca))
        return not any(sum((x*y for x,y in zip(r,F)),R.zero) for r in rows) and not sum((x*y for x,y in zip(s,A)),R.zero)
    cf=vector(c['tensor'],3);ca=vector(c['action'],6)
    require(any(cf) and any(ca))
    if f is None:require(cf[0]==1 and ca[0]==rat('1/2'))
    else:require(cf==f and ca==a)
    R,rows,s=identities(n,g)
    def lin(p,q):return sum((v*QQ_I.convert(Rational(str(x))) for v,x in zip(p,q)),R.zero)
    residuals=[lin(r,cf) for r in rows]+[lin(s,ca)]
    if c['status']=='YM_PAIR_CERTIFIED':
        if any(residuals):return False
        if t['mode']=='synthesize':
            require(c['ranks']==[exact_rank(rows,3),exact_rank([s],6)])
            require(c['ranks']==[2,5])
        return True
    if t['mode']!='check' or c['status']!='YM_PAIR_REFUTED':return False
    w=c['witness'];k=w['component'];require(type(k) is int and 0<=k<len(residuals))
    require(type(w['jets']) is list and len(w['jets'])==8)
    z=[QQ_I.convert(Rational(str(v))) for row in w['jets'] for v in vector(row,n*n-1)]
    val=QQ_I.zero
    for mon,coef in residuals[k].items():
        for x,p in zip(z,mon):
            if p:coef*=x**p
        val+=coef
    return bool(val) and val==QQ_I.convert(Rational(str(rat(w['value']))))
