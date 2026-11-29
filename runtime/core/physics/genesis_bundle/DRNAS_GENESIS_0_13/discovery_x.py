"""Mixed quadratic Lyapunov discovery; exact independent SOS certificate check."""
from fractions import Fraction as Q
from audit_reasoning import parse, plus, mul, scale


def rational(v,limit=256):
    if type(v) not in (int,str) or len(str(v))>limit: raise ValueError('rational coefficient limit')
    return Q(str(v))


def verify(t,c):
    from audit_discovery import lie, digest
    try:
        n=t['n']; d=t['degree']; assert type(n)==type(d)==int and 1<=n<=4 and 2<=d<=6
        assert c['task_sha256']==digest(t)
        assert c['kind']=='lyapunov' and c['claim']=='global_asymptotic' and c['method']=='mixed_sos' and c.get('chain')==[]
        fs=[parse(f,n,5) for f in t['field']]; assert len(fs)==n and all((0,)*n not in f for f in fs)
        p=parse(c['polynomial'],n,2); assert p and all(sum(e)==2 for e in p)
        L=lie(p,fs); assert parse(c['lie'],n,10)==L
        for target,proof in ((p,c['positive']),(scale(L,-1),c['dissipation'])):
            eps=rational(proof['epsilon'],4096); assert eps>0 and len(proof['squares'])<=1024
            total={tuple(2*int(i==j) for i in range(n)):eps for j in range(n)}
            for w,terms in proof['squares']:
                w=rational(w,4096); assert w>0 and len(terms)<=128
                f=parse(terms,n,5); assert f
                total=plus(total,scale(mul(f,f),w))
            assert total==target
        return True
    except (ValueError,KeyError,TypeError,IndexError,AssertionError,ZeroDivisionError,OverflowError):return False


def propose(t,x,fs,B):
    import sympy as s
    from audit_discovery import digest
    from reasoning_engine import enc
    n=len(x); zero=dict.fromkeys(x,0); X=s.Matrix(x)
    if t['degree']<2 or any(f.eval(zero)!=0 for f in fs):return None
    F=s.Matrix([f.as_expr() for f in fs]); A=F.jacobian(x).subs(zero)
    z=s.symbols('p:'+str(n*n)); P=s.Matrix(n,n,z)
    B.tick(); sol=s.linsolve(list(A.T*P+P*A+s.eye(n)),z)
    if sol==s.EmptySet:return None
    p=next(iter(sol))
    if any(v.free_symbols for v in p):return None
    P=s.Matrix(n,n,p)
    if P!=P.T or any(P[:i,:i].det()<=0 for i in range(1,n+1)):return None
    V=s.Poly((X.T*P*X)[0],*x); L=s.Poly(sum(V.diff(v).as_expr()*f for v,f in zip(x,F)),*x)
    def quadratic(expr):
        # Exact completion of squares, including mixed terms and semidefinite factors.
        M=s.hessian(expr,x)/2; assert s.expand(expr-(X.T*M*X)[0])==0
        out=[]
        for i in range(n):
            B.tick(); a=M[i,i]
            if a<0:return None
            if a==0:
                if any(M[i,j]!=0 for j in range(n)):return None
                continue
            row=M[:,i]; out.append((a,(row.T*X)[0]/a)); M=M-row*row.T/a
        return out
    def sos(expr):
        # Split homogeneous components; products of PSD quadratic factors are SOS.
        terms=s.Poly(expr,*x); groups={}
        for e,c in terms.terms():
            if c:groups[sum(e)]=groups.get(sum(e),0)+c*s.prod(v**j for v,j in zip(x,e))
        out=[]
        for degree,g in groups.items():
            B.tick()
            if degree==2:
                q=quadratic(g)
                if q is None:return None
            else:
                coeff,factors=s.factor_list(g,*x)
                if coeff<=0:return None
                q=[(coeff,s.Integer(1))]
                for f,power in factors:
                    if power//2:q=[(w,h*f**(power//2)) for w,h in q]
                    if power%2:
                        if s.Poly(f,*x).total_degree()!=2:return None
                        a=quadratic(f)
                        if a is None:return None
                        q=[(w*v,h*j) for w,h in q for v,j in a]
                    if len(q)>1024:return None
            out.extend(q)
        if len(out)>1024:return None
        return [[str(w),enc(s.Poly(h,*x))] for w,h in out]
    def proof(poly):
        # Choose a rational strict margin from the actual quadratic matrix.
        expr=poly.as_expr(); quad=s.hessian(expr,x).subs(zero)/2
        if any(quad[:i,:i].det()<=0 for i in range(1,n+1)):return None
        eps=1/(2*s.trace(quad.inv()))
        cert=sos(s.expand(expr-eps*sum(v*v for v in x)))
        return None if cert is None else {'epsilon':str(eps),'squares':cert}
    pos=proof(V); neg=proof(-L)
    if pos is None or neg is None:return None
    return {'task_sha256':digest(t),'kind':'lyapunov','claim':'global_asymptotic','method':'mixed_sos','chain':[],'polynomial':enc(V),'lie':enc(L),'positive':pos,'dissipation':neg}
