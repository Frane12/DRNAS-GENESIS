"""Bounded polynomial conjugacy synthesis, with exact independent verification."""
from fractions import Fraction as Q
from audit_reasoning import parse, plus, mul, scale

def compose(p, maps, n):
    out={}; one={(0,)*n:Q(1)}
    for e,c in p.items():
        term=scale(one,c)
        for i,k in enumerate(e):
            for _ in range(k):
                term=mul(term,maps[i])
                if len(term)>10000: raise ValueError('composition budget')
        out=plus(out,term)
        if len(out)>10000: raise ValueError('composition budget')
    return out

def pd(M):
    M=[r[:] for r in M]; n=len(M)
    if any(M[i][j]!=M[j][i] for i in range(n) for j in range(n)):return False
    for k in range(n):
        a=M[k][k]
        if a<=0:return False
        for i in range(k+1,n):
            for j in range(k+1,n):M[i][j]-=M[i][k]*M[k][j]/a
    return True

def verify(t,c):
    from audit_discovery import lie,digest
    try:
        n=t['n']; d=t['degree']; assert type(n)==type(d)==int and 1<=n<=4 and 2<=d<=6
        assert c['task_sha256']==digest(t) and c['kind']=='lyapunov' and c['method']=='polynomial_conjugacy' and c['claim']=='global_asymptotic' and c['chain']==[]
        fs=[parse(f,n,5) for f in t['field']]; assert len(fs)==n and all((0,)*n not in f for f in fs)
        H=[parse(f,n,3) for f in c['map']]; J=[parse(f,n,3) for f in c['inverse']]
        assert len(H)==len(J)==n and all((0,)*n not in f for f in H+J)
        X=[{tuple(int(i==j) for i in range(n)):Q(1)} for j in range(n)]
        assert [compose(f,J,n) for f in H]==X and [compose(f,H,n) for f in J]==X
        def matrix(v):
            assert len(v)==n and all(len(r)==n for r in v)
            return [[Q(a) for a in r] for r in v]
        A=matrix(c['A']); P=matrix(c['P']); assert pd(P)
        D=[[-sum(A[k][i]*P[k][j]+P[i][k]*A[k][j] for k in range(n)) for j in range(n)] for i in range(n)]; assert pd(D)
        for i in range(n):
            rhs={}
            for j in range(n):rhs=plus(rhs,scale(H[j],A[i][j]))
            assert lie(H[i],fs)==rhs
        V={}
        for i in range(n):
            for j in range(n):V=plus(V,scale(mul(H[i],H[j]),P[i][j]))
        assert V==parse(c['polynomial'],n,d) and lie(V,fs)==parse(c['lie'],n,10)
        return True
    except (ValueError,KeyError,TypeError,IndexError,AssertionError,ZeroDivisionError,OverflowError):return False

def propose(t,x,fs,B):
    import sympy as s
    from audit_discovery import digest
    from reasoning_engine import enc
    from itertools import product
    n=len(x); X=s.Matrix(x); F=s.Matrix([f.as_expr() for f in fs]); zero=dict.fromkeys(x,0)
    if t['degree']<4 or any(f.eval(zero)!=0 for f in fs):return None
    A=F.jacobian(X).subs(zero)
    p=s.Matrix(n,n,s.symbols('p:'+str(n*n))); B.tick()
    sol=s.linsolve(list(A.T*p+p*A+s.eye(n)),list(p))
    if sol==s.EmptySet:return None
    vals=next(iter(sol))
    if any(v.free_symbols for v in vals):return None
    P=s.Matrix(n,n,vals)
    if P!=P.T or any(P[:i,:i].det()<=0 for i in range(1,n+1)):return None
    for d in range(2,min(3,t['degree']//2)+1):
        B.tick(); es=[e for e in product(range(d+1),repeat=n) if 2<=sum(e)<=d]; mons=[s.prod(v**i for v,i in zip(x,e)) for e in es]
        c=s.symbols('c:'+str(n*len(mons))); h=X+s.Matrix([sum(c[i*len(mons)+j]*m for j,m in enumerate(mons)) for i in range(n)])
        eq=h.jacobian(X)*F-A*h; coeff=[v for z in eq for v in s.Poly(z,*x).coeffs()]; B.tick()
        sol=s.linsolve(coeff,c)
        if sol==s.EmptySet:continue
        vals=next(iter(sol)); free=set().union(*(v.free_symbols for v in vals)); vals=[v.subs(dict.fromkeys(free,0)) for v in vals]
        h=h.subs(dict(zip(c,vals))).applyfunc(s.expand); correction=h-X; j=X
        # Iterate formal inverse with degree truncation; exact identities required below.
        for _ in range(3):
            B.tick(); new=X-correction.subs(dict(zip(x,j)),simultaneous=True)
            j=s.Matrix([sum(v*s.prod(a**k for a,k in zip(x,e)) for e,v in s.Poly(z,*x).terms() if sum(e)<=3) for z in new])
        if any(s.expand(v)!=0 for v in h.subs(dict(zip(x,j)),simultaneous=True)-X):continue
        if any(s.expand(v)!=0 for v in j.subs(dict(zip(x,h)),simultaneous=True)-X):continue
        V=s.Poly((h.T*P*h)[0],*x); L=s.Poly(sum(V.diff(v).as_expr()*f for v,f in zip(x,F)),*x)
        cert=dict(task_sha256=digest(t),kind='lyapunov',method='polynomial_conjugacy',claim='global_asymptotic',chain=[],polynomial=enc(V),lie=enc(L),map=[enc(s.Poly(v,*x)) for v in h],inverse=[enc(s.Poly(v,*x)) for v in j],A=[[str(v) for v in row] for row in A.tolist()],P=[[str(v) for v in row] for row in P.tolist()])
        if verify(t,cert):return cert
    return None
