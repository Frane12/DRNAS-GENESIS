"""Exact triangular polynomial Lyapunov synthesis, including resonances."""
from fractions import Fraction as Q
from audit_reasoning import parse, plus, mul, scale

def verify(t,c):
    from audit_discovery import lie,digest
    try:
        assert t['n']==2 and type(t['degree']) is int and 2<=t['degree']<=6
        assert c['task_sha256']==digest(t) and c['kind']=='lyapunov' and c['claim']=='global_asymptotic' and c['method']=='triangular_sos' and c['chain']==[]
        f=[parse(z,2,5) for z in t['field']]; assert len(f)==2
        u,v=[parse(z,2,1) for z in c['map']]; assert all(sum(e)==1 for h in (u,v) for e in h)
        assert u.get((1,0),0)*v.get((0,1),0)-u.get((0,1),0)*v.get((1,0),0)!=0
        a,b=Q(c['a']),Q(c['b']); assert a>0 and b>0
        cs={int(j):Q(w) for j,w in c['forcing']}; assert 1<=len(cs)<=2 and len(cs)==len(c['forcing']) and all(j in (2,3) and 2*j<=t['degree'] and w for j,w in cs.items())
        def power(h,j):
            p={(0,0):Q(1)}
            for _ in range(j):p=mul(p,h)
            return p
        force={}
        for j,w in cs.items():force=plus(force,scale(power(u,j),w))
        assert lie(u,f)==scale(u,-a) and lie(v,f)==plus(scale(v,-b),force)
        V=plus(power(u,2),power(v,2)); D=plus(scale(power(u,2),2*a),scale(power(v,2),b)); n=len(cs)
        for j,w in cs.items():
            C=(n*w*w/b+1)/(2*j*a)
            V=plus(V,scale(power(u,2*j),C))
            square=plus(v,scale(power(u,j),-n*w/b))
            D=plus(D,plus(scale(power(square,2),b/n),power(u,2*j)))
        assert V==parse(c['polynomial'],2,t['degree'])
        assert lie(V,f)==parse(c['lie'],2,10)==scale(D,-1)
        return True
    except (ValueError,KeyError,TypeError,IndexError,AssertionError,ZeroDivisionError,OverflowError):return False

def propose(t,x,fs,B):
    import sympy as s
    from audit_discovery import digest
    from reasoning_engine import enc
    if len(x)!=2 or t['degree']<4:return None
    X=s.Matrix(x); F=s.Matrix([f.as_expr() for f in fs]); A=F.jacobian(X).subs(dict.fromkeys(x,0))
    for eigen,_,vecs in A.T.eigenvects():
        B.tick()
        if not eigen.is_Rational or eigen>=0:continue
        for vec in vecs:
            u=s.expand((vec.T*X)[0]); a=-eigen
            if s.expand((vec.T*F)[0]+a*u)!=0:continue
            for other in [s.Matrix([1,0]),s.Matrix([0,1])]:
                B.tick(); T=s.Matrix.vstack(vec.T,other.T)
                if T.det()==0:continue
                y=s.symbols('y:2'); G=(T*F).subs(dict(zip(x,T.inv()*s.Matrix(y))),simultaneous=True).applyfunc(s.expand)
                b=-G[1].coeff(y[1]); p=s.Poly(G[1]+b*y[1],*y)
                if not b.is_Rational or b<=0:continue
                # Remove linear forcing using a shear when possible.
                lin=p.coeff_monomial(y[0]); vv=(other.T*X)[0]
                if lin:
                    if b==a:continue
                    shear=-lin/(b-a); vv=s.expand(vv+shear*u); p=s.Poly(p.as_expr()-lin*y[0],*y)
                cs={e[0]:w for e,w in p.terms() if w}
                if not cs or any(e[1] or e[0] not in (2,3) or 2*e[0]>t['degree'] for e,w in p.terms() if w):continue
                V=s.expand(u*u+vv*vv+sum((len(cs)*w*w/b+1)/(2*j*a)*u**(2*j) for j,w in cs.items())); L=s.expand(sum(s.diff(V,z)*f for z,f in zip(x,F)))
                c=dict(task_sha256=digest(t),kind='lyapunov',claim='global_asymptotic',method='triangular_sos',chain=[],map=[enc(s.Poly(h,*x)) for h in (u,vv)],a=str(a),b=str(b),forcing=[[j,str(w)] for j,w in sorted(cs.items())],polynomial=enc(s.Poly(V,*x)),lie=enc(s.Poly(L,*x)))
                if verify(t,c):return c
    return None
