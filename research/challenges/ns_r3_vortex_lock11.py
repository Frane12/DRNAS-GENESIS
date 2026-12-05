import sympy as s
from fractions import Fraction as F
from random import Random
import json
x,y,z=s.symbols('x y z', real=True); X=s.Matrix([x,y,z]); r,c=s.symbols('r c',real=True)
f=(1-X.dot(X))**5
A=s.Matrix([z*y*f,-z*x*f,0])
w=s.Matrix([s.diff(A[2],y)-s.diff(A[1],z),s.diff(A[0],z)-s.diff(A[2],x),s.diff(A[1],x)-s.diff(A[0],y)])
assert s.expand(s.trace(w.jacobian([x,y,z])))==0
# Integrate monomials exactly over unit ball, normalized by pi.
def ball(poly):
    out=0
    for powers,v in s.Poly(s.expand(poly),x,y,z).terms():
        if any(j%2 for j in powers):continue
        out+=v*s.prod(s.gamma(s.Rational(j+1,2)) for j in powers)/s.gamma(s.Rational(sum(powers)+5,2))/s.pi
    return s.simplify(out)
C=s.Matrix(3,3,lambda i,j:ball(w[i]*w[j])); M=s.Matrix(3,3,lambda i,j:ball(w[i]*X[j])); assert M+M.T==s.zeros(3)
assert C[0,0]==C[1,1] and C[0,0]!=C[2,2]
assert C==s.diag(*[C[i,i] for i in range(3)])
assert s.trace(C)/2==s.Rational(524288,143416845)
# independent axisymmetric polar integral for C11/C33.
for i in [0,2]:
    p=s.Poly(s.expand(w[i]**2).subs(y,0),x,z)
    q=s.expand(sum(v*r**(a+b)*(1-c*c)**(a//2)*c**b for (a,b),v in p.terms()))
    ans=s.integrate(s.integrate(q*r*r,(c,-1,1)),(r,0,1))*(1 if i==0 else 2)
    assert s.simplify(ans-C[i,i])==0
# Sphere moments of projected symmetric tensor and skew tensor, normalized by 4pi.
def moment(ids):
    counts=[ids.count(i) for i in range(3)]
    if any(n%2 for n in counts):return F(0)
    if len(ids)==2:return F(1,3)
    return F(1,5) if 4 in counts else F(1,15)
rng=Random(1107)
for _ in range(512):
    a,b,c,d,e=[rng.randint(-12,12) for _ in range(5)]
    S=[[a,b,c],[b,d,e],[c,e,-a-d]]
    a,b,c=[rng.randint(-12,12) for _ in range(3)]
    K=[[0,a,b],[-a,0,c],[-b,-c,0]]
    norm=lambda T:sum(v*v for row in T for v in row)
    v2=sum((K[i][j]+S[i][j])*(K[i][k]+S[i][k])*moment([j,k]) for i in range(3) for j in range(3) for k in range(3))
    p2=sum(S[i][j]*S[k][l]*moment([i,j,k,l]) for i in range(3) for j in range(3) for k in range(3) for l in range(3))
    assert v2-p2==F(norm(K),3)+F(norm(S),5)
print(json.dumps({'stress_over_pi': [str(C[i,i]) for i in range(3)],'stress_anisotropy_over_pi':str(C[2,2]-C[0,0]),'initial_moment_over_pi':str(M),'exact_sphere_moment_fixtures':512,'independent_axisymmetric_replay':2,'scope':'initial-profile integral and angular moment algebra, not PDE trajectory','global_regularity':'UNKNOWN'},indent=2))
