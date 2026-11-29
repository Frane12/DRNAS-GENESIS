"""LYAP04: standalone exact symbolic Fourier test, periodic 3D NS, initial rates only."""
import sympy as s
from time import perf_counter
start=perf_counter()
x,y,z=s.symbols('x y z', real=True); a,b,c,d,nu=s.symbols('a b c d nu',real=True)
X,Y,W=s.symbols('X Y W',nonzero=True); coords=(x,y,z)
def avg(f):
    def repl(t):
        p=s.expand(t.args[0]); m,n,l=(p.coeff(q) for q in coords)
        assert all(i.is_Integer for i in (m,n,l))
        e=X**m*Y**n*W**l
        return (e-1/e)/(2*s.I) if t.func==s.sin else (e+1/e)/2
    g=s.expand(s.expand(f).replace(lambda t:t.func in (s.sin,s.cos),repl))
    return s.factor(g.coeff(X,0).coeff(Y,0).coeff(W,0))
u=s.Matrix([a*s.sin(y), b*s.sin(z), c*s.sin(x)+d*s.sin(x+y)])
J=u.jacobian(coords); D=(J+J.T)/2; O=(J-J.T)/2
p=2*b*d*s.cos(z)*s.cos(x+y)/3
H=s.hessian(p,coords); lap=lambda f:sum(s.diff(f,q,2) for q in coords)
LD=D.applyfunc(lap); assert s.simplify(lap(p)+s.trace(J*J))==0
assert s.trace(D)==0
R=s.factor(avg(D.det())); D2=D*D
terms={'R':R,'strain':avg(-s.trace(D2*D2)),'rotation':avg(-s.trace(D2*O*O)),'pressure':avg(-s.trace(D2*H)),'viscous':avg(nu*s.trace(D2*LD))}
terms['Rdot']=s.factor(sum(v for k,v in terms.items() if k!='R'))
print(terms,flush=True)
# Independent direct differentiation of velocity from NSE; same zero-mode averaging.
ut=-(J*u)-s.Matrix([s.diff(p,q) for q in coords])+nu*u.applyfunc(lap)
Jt=ut.jacobian(coords); Dt=(Jt+Jt.T)/2
rdot_direct=avg(s.trace(D.adjugate()*Dt))
assert s.expand(rdot_direct-terms['Rdot'])==0
print('direct velocity derivative agrees:',rdot_direct,flush=True)
for vals in [(16,16,16,-16,1),(16,16,16,16,1),(12,1,12,-7,1),(12,0,12,-7,1),(1,1,1,-1,1)]:
    sub=dict(zip((a,b,c,d,nu),vals)); print(vals,{n:v.subs(sub) for n,v in terms.items()})
print('elapsed',perf_counter()-start)
# Second independent field, selected by a numerical search for opposite pressure sign.
# All reported values below are re-evaluated exactly as Laurent polynomials.
from itertools import product
u2=s.Matrix([-s.sin(y-z)-2*s.cos(x+y),2*s.cos(x+y)-s.cos(x+y-z),2*s.cos(x+y)-s.cos(x+y-z)])
J2=u2.jacobian(coords); D=(J2+J2.T)/2; O=(J2-J2.T)/2
assert s.trace(J2)==0
V=(X,Y,W)
def fourier(f):
    def repl(t):
        arg=s.expand(t.args[0]); m=tuple(arg.coeff(q) for q in coords); e=s.prod(q**j for q,j in zip(V,m))
        return (e-1/e)/(2*s.I) if t.func==s.sin else (e+1/e)/2
    return s.expand(s.expand(f).replace(lambda t:t.func in (s.sin,s.cos),repl))
def zero(f):return s.factor(s.expand(f).coeff(X,0).coeff(Y,0).coeff(W,0))
def der(f,i):return s.expand(s.I*V[i]*s.diff(f,V[i]))
src=fourier(s.trace(J2*J2)); assert zero(src)==0
p2=0
for term in s.Add.make_args(src):
    wave=tuple(term.as_powers_dict().get(q,0) for q in V); norm=sum(i*i for i in wave)
    if norm:p2+=term/norm
assert s.expand(sum(der(der(p2,i),i) for i in range(3))+src)==0
H2=s.Matrix(3,3,lambda i,j:der(der(p2,i),j)); Df=D.applyfunc(fourier); Of=O.applyfunc(fourier)
pressure=zero(-s.trace(Df*Df*H2)); other=zero(-s.trace(Df**4+Df*Df*Of*Of))
assert pressure==-s.Rational(19,9)
print('opposite pressure sign exact:',pressure,'inviscid Rdot:',s.factor(pressure+other))
print('total elapsed',perf_counter()-start)
