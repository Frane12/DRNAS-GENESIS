import sympy as s
from fractions import Fraction as Q
x,y,z,c,r=s.symbols('x y z c r',real=True)
a,k=s.symbols('a k',positive=True)
r2=x*x+y*y+z*z
coords=(x,y,z)
def lap(v):
    return v.applyfunc(lambda f:sum(s.diff(f,q,2) for q in coords))
def curl(v):
    return s.Matrix([s.diff(v[2],y)-s.diff(v[1],z),s.diff(v[0],z)-s.diff(v[2],x),s.diff(v[1],x)-s.diff(v[0],y)])
wA=a**(-s.Rational(5,2))*s.Matrix([-y,x,0])*s.exp(-r2/a)
vecA=a**(-s.Rational(7,2))*s.Matrix([-z*y,z*x,0])*s.exp(-r2/a)
assert (4*wA.diff(a)-lap(wA)).applyfunc(s.simplify)==s.zeros(3,1)
assert (4*vecA.diff(a)-lap(vecA)).applyfunc(s.simplify)==s.zeros(3,1)
dA=curl(vecA)
w=wA.subs(a,1); d=dA.subs(a,1)
sub={x:x/s.sqrt(a),y:y/s.sqrt(a),z:z/s.sqrt(a)}
assert (wA-a**-2*w.subs(sub,simultaneous=True)).applyfunc(s.simplify)==s.zeros(3,1)
assert (dA-a**-3*d.subs(sub,simultaneous=True)).applyfunc(s.simplify)==s.zeros(3,1)
Jw=w.jacobian(coords); Jd=d.jacobian(coords)
assert s.simplify(s.trace(Jw))==0
assert s.simplify(s.trace(Jd))==0
assert s.simplify(w.dot(d))==0
assert s.simplify(s.trace(Jw*Jd))==0
f=s.exp(-r*r); J=s.Function('J')(r); Jp=r**4*f**2
p2=-s.Rational(2,3)*J/r**3
p0p=s.Rational(2,3)*r*f**2
p0source=s.simplify(-(s.diff(p0p,r)+2*p0p/r))
p2source=s.simplify(-(s.diff(p2,r,2)+2*s.diff(p2,r)/r-6*p2/r**2).subs({s.diff(J,r,2):s.diff(Jp,r),s.diff(J,r):Jp}))
assert s.simplify(p0source+p2source*(3*c*c-1)/2-(4*r*r*(1-c*c)-2)*f**2)==0
assert s.simplify(s.trace(Jw*Jw)-(4*x*x+4*y*y-2)*s.exp(-2*r2))==0
Aint=s.integrate(s.sqrt(1-c*c)*(3*c*c-1)*(1-c*c),(c,-1,1))
Bint=s.integrate(s.sqrt(1-c*c)*(3*c*c-1)**2,(c,-1,1))
Cint=s.integrate(s.sqrt(1-c*c)*c*c*(1-c*c),(c,-1,1))
assert (Aint,Bint,Cint)==(-3*s.pi/16,5*s.pi/16,s.pi/16)
assert s.simplify(s.pi**2/4*s.integrate(r**5*f**4,(r,0,s.oo)))==s.pi**2/256
ell=k**-4; amp=k
assert s.simplify(amp**4*ell**2)==k**-4
assert s.simplify(amp**3*ell)==k**-1
assert amp**4==k**4
assert s.simplify(amp**5*ell)==k
assert s.simplify(amp**2*ell**3)==k**-10
assert s.simplify(amp**2*ell)==k**-2
count=0
for nu in (Q(1,100),Q(1,10),Q(1),Q(10),Q(100)):
    for target in (Q(1),Q(2),Q(10),Q(100)):
        for Eul in (Q(-100),Q(-1),Q(0),Q(1),Q(100)):
            K=1+2*target*nu
            kk=2
            for i in range(100):
                P=K**4-Q(1,kk**4)
                D=K**3+Q(1,kk)
                Rprime=(K**5+kk)*Eul+nu*(-K**4+kk**4)
                if P>target*nu*D and Rprime>0: break
                kk*=2
            else:
                raise AssertionError("abstract rational sign check failed")
            count+=1
assert count==100
print("Gaussian heat identities, pressure source, angular moments, scaling: PASS")
print("F'(0) =",s.pi**2/256)
print("Abstract rational sign cases: 100/100 (not computed fluid fields)")
print("native_CORE=NOT_RUN; analytic_review=PENDING; global_regularity=UNKNOWN")
