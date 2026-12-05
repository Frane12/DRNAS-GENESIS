import sympy as s
from fractions import Fraction
r,c=s.symbols('r c',real=True)
x,y,z=s.symbols('x y z',real=True)
# poloidal compact profile, v = curl [f(r^2) (z y,-z x,0)]
# curl of vector potential computed globally inside ball; f=(1-r^2)^m.
m=5
f=(1-x*x-y*y-z*z)**m
A=s.Matrix([z*y*f,-z*x*f,0])
w=s.Matrix([s.diff(A[2],y)-s.diff(A[1],z),s.diff(A[0],z)-s.diff(A[2],x),s.diff(A[1],x)-s.diff(A[0],y)])
J=w.jacobian([x,y,z]); assert s.expand(s.trace(J))==0
q=s.expand(sum(w[i]*a for i,a in enumerate((x,y,z))))
e=s.expand(w.dot(w)/2)
source=s.expand(-s.trace(J*J))
D=s.expand(sum(i*i for i in J))
# axisym: substitute y=0, x^2=r^2(1-c^2), z=r*c
# these are even in x,y, etc

def sph(poly):
    p=s.Poly(poly.subs(y,0),x,z)
    assert all(i%2==0 for (i,j),v in p.terms())
    return s.expand(sum(v*r**(i+j)*(1-c*c)**(i//2)*c**j for (i,j),v in p.terms()))
Q=s.simplify(sph(q)/r); E=sph(e); S=sph(source); DD=sph(D)
P2=s.legendre(2,c)
q2=s.simplify(s.Rational(5,2)*s.integrate(Q*P2,(c,-1,1)))
assert s.expand(Q-q2*P2)==0
p2src=s.expand(s.Rational(5,2)*s.integrate(S*P2,(c,-1,1)))
e2=s.expand(s.Rational(5,2)*s.integrate(E*P2,(c,-1,1)))
# Green reconstruction using polynomial coefficients n=j+2; resonance may need log (smooth polynomial source implies n>l)
pol=s.Poly(p2src,r); p2=0
for (j,),v in pol.terms():
    n=j+2
    assert n>2
    p2+=v*r**n/((n-2)*(n+3))-v*r**2/(5*(n-2))
p2=s.expand(p2)
out=s.simplify(p2.subs(r,1)); assert s.simplify(s.diff(p2,r).subs(r,1)+3*out)==0
assert s.expand(s.diff(p2,r,2)+2*s.diff(p2,r)/r-6*p2/r**2-p2src)==0
# independent flux via Green swapping: direct p2 formula vs integrate q2 using monomial moments.
F=-s.Rational(4,5)*s.integrate(s.expand((p2+e2)*q2),(r,0,1)) # divided by pi
# pressure inverse is self adjoint in r^2 dr. q2/r^2 effective forcing can have singularity; instead directly check Green integrals via swap and rational powers.
F_p=0
for (i,),a in s.Poly(q2,r).terms():
    for (j,),b in pol.terms():
        n=j+2
        F_p+=-s.Rational(4,5)*a*b*(1/s.Integer((n-2)*(n+3)*(i+n+1))-1/s.Integer(5*(n-2)*(i+3)))
assert s.simplify(F-F_p+s.Rational(4,5)*s.integrate(s.expand(e2*q2),(r,0,1)))==0
if F<0: F=-F; q2=-q2; w=-w
assert F>0 and out!=0

def integrate(poly,power):
    return s.simplify(2*s.integrate(s.integrate(s.expand(r**power*poly),(c,-1,1)),(r,0,1))) # /pi
E0=integrate(E,2); D0=integrate(DD,2); M0=integrate(E,1); Dw=integrate(DD,1)
assert E0>0 and D0>0 and M0>0 and Dw>0
# w origin zero, weighted center identity amplitude A = Dw/F.
assert w.subs({x:0,y:0,z:0})==s.zeros(3,1)
A0=s.simplify(Dw/F); C0=s.simplify(D0/E0)
# u = A nu/ell w(x/ell), ell'= -C0 nu /ell. E' matches -nu grad.
assert s.simplify(E0*C0-D0)==0
assert s.simplify(A0*F-Dw)==0
print('F/pi=',F,float(F));print('E/pi=',E0,'Dglobal/pi=',D0,'M/pi=',M0,'Dweighted/pi=',Dw); print('A=',A0,float(A0),'c=',C0,float(C0),'p2_exterior=',out,float(out))
print('q2=',s.factor(q2));print('w orientation=',s.factor(w[0])); print('PASS')
