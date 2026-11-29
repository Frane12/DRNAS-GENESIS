"""LYAP01 experimental exact tests. Standalone, not integrated DRNAS runtime."""
import sympy as s
from itertools import product
from time import perf_counter
x,y,z=s.symbols('x y z', real=True)
nu=s.symbols('nu', positive=True)
X=s.Matrix([x,y,z]); F=s.Matrix([y*z-nu*x,x*z-2*nu*y,-2*x*y-3*nu*z])
def lie(V): return s.expand(sum(s.diff(V,q)*f for q,f in zip(X,F)))
a,b,c=s.symbols('a b c'); V=a*x*x+b*y*y+c*z*z
p=s.Poly(lie(V),x,y,z)
M=s.Matrix([[s.diff(p.coeff_monomial(x*y*z),q) for q in (a,b,c)]])
print('cancellation matrix',M,'nullspace',M.nullspace())
# Search integer weights in increasing sum, without supplying the candidate.
start=perf_counter()
weights=next(w for w in sorted(product(range(1,7),repeat=3),key=lambda w:(sum(w),w)) if M*s.Matrix(w)==s.zeros(1,1))
W=s.expand(V.subs(dict(zip((a,b,c),weights))))
R=lie(W); bound=s.expand(R+2*nu*W)
assert all(k.is_nonpositive for k in s.Poly(bound,x,y,z).coeffs())
assert all(sum(m)%2==0 and all(j%2==0 for j in m) for m in s.Poly(bound,x,y,z).monoms())
print('weights',weights,'V',W,'dV',R,'dV+2nu V',bound,'ms',(perf_counter()-start)*1000)
Z=x*x+2*y*y+3*z*z
RZ=lie(Z); witness={x:5,y:5,z:-5,nu:1}; assert RZ.subs(witness)>0
print('Z',Z,'dZ',RZ,'witness',RZ.subs(witness))
# Exact 3D periodic NS test at initial time: search signs of two Fourier modes.
A=s.symbols('A',positive=True)
def avg(f):
    # Fourier constant coefficient, via exact Laurent polynomial algebra.
    X,Y=s.symbols('X Y', nonzero=True)
    def repl(t):
        if t.func not in (s.sin,s.cos): return t
        k=s.expand(t.args[0]); m=k.coeff(x); n=k.coeff(y); e=X**m*Y**n
        return (e-1/e)/(2*s.I) if t.func==s.sin else (e+1/e)/2
    g=s.expand(f.replace(lambda t:t.func in (s.sin,s.cos),repl))
    return s.simplify(g.coeff(X,0).coeff(Y,0))
def curl(v):return s.Matrix([s.diff(v[2],y)-s.diff(v[1],z),s.diff(v[0],z)-s.diff(v[2],x),s.diff(v[1],x)-s.diff(v[0],y)])
for sign in (1,-1):
    u=s.Matrix([A*s.sin(y),0,A*(s.sin(x)+sign*s.sin(x+y))]); omega=curl(u)
    assert sum(s.diff(u[i],X[i]) for i in range(3))==0
    stretch=avg(sum(omega[i]*omega[j]*s.diff(u[i],X[j]) for i in range(3) for j in range(3)))
    dissip=avg(sum(s.diff(omega[i],q)**2 for i in range(3) for q in X))
    energy_dissip=avg(sum(s.diff(u[i],q)**2 for i in range(3) for q in X))
    print('sign',sign,'stretch',stretch,'enstrophy dissipation',dissip,'energy dissipation',energy_dissip)
    if stretch.is_positive:
        growth=s.expand(stretch-nu*dissip)
        assert growth.subs({A:16,nu:1})==256
        print('u',u.T,'omega',omega.T,'half enstrophy derivative',growth,'at A=16 nu=1:',growth.subs({A:16,nu:1}),'half energy derivative',-nu*energy_dissip,'at A=16 nu=1:',(-nu*energy_dissip).subs({A:16,nu:1}))
        break
else: raise AssertionError('no positive stretching found')
