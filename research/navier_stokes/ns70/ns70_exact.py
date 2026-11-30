"""NS70: initial-time vorticity maximum and pressure controls on T^3.
Derived from ns70.py and pressure_check.py; no global regularity claim.
"""
import json
import sympy as s

x,y,z,a,b,c,nu = s.symbols('x y z a b c nu', real=True)
X=(x,y,z)
u=s.Matrix([a*s.sin(x)*s.cos(y)+c*s.sin(y)**3*s.sin(z),-a*s.cos(x)*s.sin(y),b*s.sin(y)])
J=u.jacobian(X)
w=s.Matrix([s.diff(u[2],y)-s.diff(u[1],z),s.diff(u[0],z)-s.diff(u[2],x),s.diff(u[1],x)-s.diff(u[0],y)])
L=lambda f: sum(s.diff(f,q,2) for q in X)
O=dict.fromkeys(X,0)
assert s.simplify(s.trace(J))==0
assert w==s.Matrix([b*s.cos(y),c*s.sin(y)**3*s.cos(z),2*a*s.sin(x)*s.sin(y)-3*c*s.sin(y)**2*s.cos(y)*s.sin(z)])
assert u.subs(O)==s.zeros(3,1) and w.jacobian(X).subs(O)==s.zeros(3)
assert w.subs(O)==s.Matrix([b,0,0])
assert (J*w).subs(O)==s.Matrix([a*b,0,0])
assert w.applyfunc(L).subs(O)==s.Matrix([-b,0,0])
# |w_y| <= |c sin(y)|, |w_z| <= (2|a|+3|c|)|sin(y)|.
# Thus |w|^2 <= b^2 cos^2(y)+(c^2+(2|a|+3|c|)^2)sin^2(y).
# The rational witness satisfies the sufficient bound and attains b at the origin.
params={a:s.Integer(1),b:s.Integer(4),c:s.Rational(1,4),nu:s.Rational(1,20)}
margin=(b*b-c*c-(2*a+3*c)**2).subs(params)
assert margin==s.Rational(67,8) and margin>0
rate=(b*(a-nu)).subs(params)
assert rate==s.Rational(19,5)
p=a*a/4*(s.cos(2*x)+s.cos(2*y))+a*c/4*s.sin(x)*s.sin(2*y)*s.sin(z)-a*c/24*s.sin(x)*s.sin(4*y)*s.sin(z)
assert s.trigsimp(s.expand_trig(L(p)+s.trace(J*J)))==0
assert s.diff(p,x,2).subs(O)==-a*a
strain_rate=s.simplify((-J*J-s.hessian(p,X)+nu*J.applyfunc(L))[0,0].subs(O))
assert strain_rate==-2*a*nu
print(json.dumps({'audit':'PASS','scope':'Smooth unforced periodic NS initial datum; exact identities and sufficient initial maximum bound only','initial_max_vorticity':'4','initial_max_lower_right_growth':str(rate),'maximum_bound_margin':str(margin),'pressure_poisson_residual':'0','material_strain_rate':str(strain_rate.subs(params)),'global_regularity':'UNKNOWN','nhc_receipt':False},sort_keys=True))
