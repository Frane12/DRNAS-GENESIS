import sympy as s
from math import prod
x,y,z,d=s.symbols('x y z d', real=True); X=s.Matrix([x,y,z]); r1=X-s.Matrix([0,d,0]);r2=X+s.Matrix([0,d,0]);
J1=s.Matrix([[0,-1,0],[1,0,0],[0,0,0]]);J2=s.Matrix([[0,0,0],[0,0,-1],[0,1,0]])
a=J1*r1;b=J2*r2
Da=J1-a*r1.T;Db=J2-b*r2.T
F=Db*a+Da*b
G=F.jacobian(X)-2*F*X.T
T=a*b.T+b*a.T
for label,P in [('cross0',F),('cross1',G),('crossm',T)]:
    p=s.Poly(s.expand(sum(v*v for v in P)),x,y,z,d);out=0
    for (i,j,k,l),coef in p.terms():
        if any(n%2 for n in (i,j,k)):continue
        m=prod(s.Rational(s.factorial2(n-1),4**(n//2)) for n in (i,j,k))
        out+=coef*m*d**l
    print(label,s.factor(out),s.Poly(out,d).terms())
print('F',s.simplify(F))
