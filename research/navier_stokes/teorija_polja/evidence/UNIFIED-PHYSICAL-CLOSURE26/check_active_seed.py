"""Independent NEMESIS workstream: exact periodic seed for active R³ localization."""
import sympy as s
x,y,z,e=s.symbols('x y z e',real=True)
u=s.Matrix([s.sin(z)+e*s.cos(y),s.cos(z)+s.sin(x),s.cos(x)+e*s.sin(x+y)])
J=u.jacobian([x,y,z])
w=s.Matrix([J[2,1]-J[1,2],J[0,2]-J[2,0],J[1,0]-J[0,1]])
def avg(p):
    for k in (z,y,x):p=s.integrate(s.expand(p),(k,0,2*s.pi))
    return s.simplify(p/(2*s.pi)**3)
assert s.trace(J)==0
assert s.simplify((w-u).subs(e,0))==s.zeros(3,1)
assert avg((w.T*J*w)[0])==e**2/4
assert avg(sum(q*q for q in w.jacobian([x,y,z])))==2+5*e**2/2
assert avg((u.T*u)[0]/2)==1+e**2/2
assert avg((w.T*w)[0]/2)==1+3*e**2/4
smp={e:0,x:0,y:0,z:s.pi/4}
assert s.simplify(((w.T*J*w)[0]/(w.T*w)[0]).subs(smp))==s.Rational(1,4)
print('Independent exact divergence, Beltrami, alpha, P, D, E and Z checks passed')
