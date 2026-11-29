"""LYAP02 standalone experiment: exact Fourier averages and monomial functional search.
Not integrated DRNAS, not a global regularity proof.
"""
import sympy as s
from itertools import product
from time import perf_counter
x,y,z=s.symbols('x y z',real=True)
A,k,nu=s.symbols('A k nu', positive=True)
X,Y,W=s.symbols('X Y W',nonzero=True)
coords=(x,y,z)
def avg(f):
    def repl(t):
        phase=s.expand(t.args[0]/k)
        m,n,l=phase.coeff(x),phase.coeff(y),phase.coeff(z)
        assert m.is_Integer and n.is_Integer and l.is_Integer
        e=X**m*Y**n*W**l
        return (e-1/e)/(2*s.I) if t.func==s.sin else (e+1/e)/2
    g=s.expand(s.expand(f).replace(lambda t:t.func in (s.sin,s.cos),repl))
    return s.simplify(g.coeff(X,0).coeff(Y,0).coeff(W,0))
def curl(u): return s.Matrix([s.diff(u[2],y)-s.diff(u[1],z),s.diff(u[0],z)-s.diff(u[2],x),s.diff(u[1],x)-s.diff(u[0],y)])
def metrics(u):
    assert s.expand(sum(s.diff(u[i],coords[i]) for i in range(3)))==0
    w=curl(u)
    E=avg(u.dot(u))/2; Z=avg(w.dot(w))/2
    P=avg(sum(s.diff(v,q)**2 for v in w for q in coords))/2
    S=avg(sum(w[i]*w[j]*s.diff(u[i],coords[j]) for i,j in product(range(3),repeat=2)))
    return tuple(map(s.factor,(E,Z,P,S,-2*nu*Z,S-2*nu*P)))
start=perf_counter()
fields={sign:s.Matrix([A*s.sin(k*y),0,A*(s.sin(k*x)+sign*s.sin(k*(x+y)))]) for sign in (-1,1)}
results={sign:metrics(u) for sign,u in fields.items()}
for sign,vals in results.items(): print('sign',sign,'E,Z,P,S,Edot,Zdot:',vals)
E,Z,P,S,Ed,Zd=results[-1]
assert all(s.expand(a-b)==0 for a,b in zip((E,Z,P,S,Ed,Zd),(3*A**2/4,A**2*k**2,3*A**2*k**4/2,A**3*k**3/4,-2*A**2*k**2*nu,A**2*k**3*(A-12*k*nu)/4)))
assert results[1][:3]==results[-1][:3] and results[1][3]==-S
p,q=s.symbols('p q',real=True)
logder=s.factor(p*Ed/E+q*Zd/Z)
print('log derivative E^p Z^q:',logder)
print('threshold A:',s.solve(logder,A))
# Find positive integer-amplitude counterexamples to 7x4 monomial family.
for pp,qq in product(range(-3,4),range(1,5)):
    f=logder.subs({p:pp,q:qq,k:1,nu:1})
    a=next(i for i in range(1,100) if f.subs(A,i)>0)
    assert f.subs(A,a)>0
print('monomial family: 28/28 refuted at integer witnesses')
# General positive power correction for the two fields, not the whole NS equation.
# log(F) = log Z + c sqrt(E)/nu ; derivative exact.
c=s.symbols('c',real=True)
# Fixed k parameter; the identity only concerns initial fields.
Lk=s.simplify(Zd/Z+c*Ed/(2*nu*k*s.sqrt(E)))
c0=s.solve(s.expand(Lk).coeff(A),c)[0]
assert s.simplify(Lk.subs(c,c0)+3*nu*k**2)==0
print('fixed-k correction log derivative:',Lk,'c:',c0,'result:',s.simplify(Lk.subs(c,c0)))
# A fully 3-coordinate-dependent extension of the original 2D3C family.
for sign in (-1,1):
    u=fields[sign]+s.Matrix([0,A*s.sin(k*z),0])
    e3,z3,p3,s3,ed3,zd3=metrics(u)
    expected=(A*A,5*A*A*k*k/4,7*A*A*k**4/4,-sign*A**3*k**3/4,-5*nu*A*A*k*k/2,-sign*A**3*k**3/4-7*nu*A*A*k**4/2)
    assert all(s.expand(a-b)==0 for a,b in zip((e3,z3,p3,s3,ed3,zd3),expected))
    print('3D sign',sign,'E,Z,P,S,Edot,Zdot:',(e3,z3,p3,s3,ed3,zd3))
    if sign==-1:
        log3=s.factor(p*ed3/e3+q*zd3/z3)
        print('3D log derivative:',log3)
        for pp,qq in product(range(-3,4),range(1,5)):
            f=log3.subs({p:pp,q:qq,k:1,nu:1})
            a=next(i for i in range(1,100) if f.subs(A,i)>0)
            assert f.subs(A,a)>0
        print('3D monomial family: 28/28 refuted')
        corr=s.expand(zd3/z3+c*ed3/(2*nu*k*s.sqrt(e3)))
        c3=s.solve(corr.coeff(A),c)[0]
        assert s.simplify(corr.subs(c,c3)+s.Rational(14,5)*nu*k*k)==0
        print('3D fixed-k correction coefficient:',c3,'log derivative:',s.simplify(corr.subs(c,c3)))
# Algebra of conditional general bound: Ed=-2nu Z, Zd<= K Z^3/nu^3.
K,e,w=s.symbols('K e w',positive=True)
G=1/w-K*e/(2*nu**4)
assert s.simplify(s.diff(G,e)*(-2*nu*w)+s.diff(G,w)*(K*w**3/nu**3))==0
print('conditional barrier:',G,'derivative on upper-bound model = 0; actual derivative >= 0')
print('elapsed seconds',perf_counter()-start)
