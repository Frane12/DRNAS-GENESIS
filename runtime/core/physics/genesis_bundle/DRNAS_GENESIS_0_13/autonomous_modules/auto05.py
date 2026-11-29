"""Autonomous bounded linear coordinate search and Lyapunov synthesis."""
import sympy as S
from itertools import combinations,product
from .audit05 import parse,verify,digest

def enc(z,x):return [[str(c),list(m)] for m,c in sorted(S.Poly(z,*x).terms()) if c]
def mat(A):return [[str(v) for v in r] for r in A.tolist()]
def search(t):
    n,f=parse(t); x=S.symbols('x:'+str(n)); y=S.symbols('y:'+str(n)); F=S.Matrix([sum(S.Rational(c.numerator,c.denominator)*S.prod(v**k for v,k in zip(x,m)) for m,c in p.items()) for p in f]); J=F.jacobian(x).subs(dict.fromkeys(x,0))
    tried=[]; bases=[('identity',S.eye(n))]; ev=[]
    for _,_,vs in J.eigenvects():
        ev.extend(v for v in vs if all(q.is_Rational for q in v))
    for cols in combinations(ev,n):bases.append(('linear_eigenbasis',S.Matrix.hstack(*cols)))
    # Nonlinear coefficients reveal candidate invariant directions in the state vector.
    cols=[]
    for m in sorted(set().union(*(set(S.Poly(g,*x).monoms()) for g in F))):
        if sum(m)<2:continue
        v=S.Matrix([S.Poly(g,*x).coeff_monomial(m) for g in F]);
        if v!=S.zeros(n,1):cols.append(v/v[next(i for i,c in enumerate(v) if c)])
    if n==2:
        for b in cols:
            # Combine a nonlinear direction with its trace-corrected image under the Jacobian.
            bases.append(('jacobian_nonlinear_direction',S.Matrix.hstack(J*b-S.trace(J)*b,b)))
    unique=[]
    for v in cols+ev+[S.eye(n)[:,i] for i in range(n)]:
        if v not in unique:unique.append(v)
    for c in combinations(unique[:9],n):bases.append(('nonlinear_directions',S.Matrix.hstack(*c)))
    def finish(T,G,V,method):
        B=T.inv(); L=S.expand(sum(S.diff(V,z)*g for z,g in zip(y,G))); W=S.expand(V.subs(dict(zip(y,B*S.Matrix(x))),simultaneous=True)); R=S.expand(sum(S.diff(W,z)*g for z,g in zip(x,F)))
        c={'task_sha256':digest(t),'T':mat(T),'inverse':mat(B),'transformed_field':[enc(g,y) for g in G],'V_y':enc(V,y),'V_x':enc(W,x),'lie_y':enc(L,y),'lie_x':enc(R,x),'claim':'STRICT_DECAY'}
        if not verify(t,c):c['claim']='NONINCREASING'
        return c if verify(t,c) else None
    # Linear Lyapunov equation is an additional strategy, not evidence until audited.
    if all(sum(m)<=1 for p in f for m in p):
        a=S.symbols('p:'+str(n*(n+1)//2)); P=S.zeros(n);k=0
        for i in range(n):
            for j in range(i,n):P[i,j]=P[j,i]=a[k];k+=1
        sol=S.linsolve(list(J.T*P+P*J+S.eye(n)),a)
        for s in sol:
            if all(v.is_Rational for v in s):
                V=(S.Matrix(y).T*P.subs(dict(zip(a,s)))*S.Matrix(y))[0]; c=finish(S.eye(n),J*S.Matrix(y),V,'linear_lyapunov')
                tried.append('linear_lyapunov')
                if c:return {'status':'VERIFIED_LOCAL','method':'linear_lyapunov','trace':tried,'certificate':c}
    seen=set()
    for method,T in bases[:100]:
        key=tuple(T)
        if key in seen or not T.det():continue
        seen.add(key);tried.append(method);G=(T.inv()*F.subs(dict(zip(x,T*S.Matrix(y))),simultaneous=True)).applyfunc(S.expand)
        mon=[z**k for z in y for k in (2,4)]; deriv=[S.Poly(sum(S.diff(v,z)*g for z,g in zip(y,G)),*y) for v in mon]
        rows=sorted({m for p in deriv for m in p.monoms() if any(k%2 for k in m)})
        A=S.Matrix([[p.coeff_monomial(m) for p in deriv] for m in rows]) if rows else S.zeros(0,len(mon)); ns=A.nullspace(); candidates=ns+[-v for v in ns]
        if len(ns)<=6:candidates += [sum((a*b for a,b in zip(co,ns)),S.zeros(len(mon),1)) for co in product((0,1),repeat=len(ns)) if sum(co)>1]
        for co in candidates:
            if any(v<0 for v in co) or not all(co[2*i] or co[2*i+1] for i in range(n)):continue
            V=sum(v*m for v,m in zip(co,mon));c=finish(T,G,V,method)
            if c:return {'status':'VERIFIED_LOCAL','method':method,'trace':tried,'certificate':c}
    return {'status':'UNKNOWN','trace':tried,'certificate':None}
