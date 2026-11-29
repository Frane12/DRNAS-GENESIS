import sympy as s
h,nu,Q = s.symbols('h nu Q', positive=True)
# h = T-t, so d/dt = -d/dh
A = 8*nu**s.Rational(3,2)/(3*s.sqrt(3)*Q**2)
W = A/s.sqrt(h)
E = 2*nu*A*s.sqrt(h)
P = (3*Q/(4*nu))**4*W**3
N = Q*W**s.Rational(3,4)*P**s.Rational(3,4)
checks = {
 'energy_residual': s.simplify(-s.diff(E,h)+nu*W),
 'enstrophy_residual': s.simplify(-s.diff(W,h)-2*N+2*nu*P),
 'q_ratio': s.simplify(N/(W**s.Rational(3,4)*P**s.Rational(3,4))),
 'cauchy_ratio_2EP_over_W2': s.simplify(2*E*P/W**2),
 'enstrophy_growth_residual': s.simplify(-s.diff(W,h)-27*Q**4*W**3/(128*nu**3)),
}
assert checks['energy_residual']==checks['enstrophy_residual']==checks['enstrophy_growth_residual']==0
assert checks['q_ratio']==Q and checks['cauchy_ratio_2EP_over_W2']==3
for k,v in checks.items(): print(k, '=', v)
# Spatial counterexample to energy => uniform critical L3; not an NS solution.
# Inside the unit ball the smooth solenoidal cutoff is identically one.
x,y,z = s.symbols('x y z', real=True)
coords=(x,y,z); r2=x*x+y*y+z*z
uvec=s.Matrix([-y,x,0])/(h+r2)
X=s.Matrix([-y,x,0])
J=uvec.jacobian(coords)
lap=uvec.applyfunc(lambda f:sum(s.diff(f,v,2) for v in coords))
res=(-uvec.diff(h)+J*uvec-nu*lap)
fac=(h+r2+nu*(10*h+2*r2))/(h+r2)**3
assert s.simplify(s.trace(J))==0
assert s.simplify(X.dot(res)-X.dot(X)*fac)==0
w0=s.Matrix([s.diff(uvec[2],y)-s.diff(uvec[1],z),s.diff(uvec[0],z)-s.diff(uvec[2],x),s.diff(uvec[1],x)-s.diff(uvec[0],y)]).subs({x:0,y:0,z:0})
assert w0==s.Matrix([0,0,2/h])
print('divergence = 0; curl at origin =',w0.T)
print('azimuthal residual coefficient =',fac)
r=s.symbols('r',positive=True)
I2=s.integrate(r**4/(h+r**2)**2,r)
I3=s.integrate(r**5/(h+r**2)**3,r)
assert s.simplify(s.diff(I2,r)-r**4/(h+r*r)**2)==0
assert s.simplify(s.diff(I3,r)-r**5/(h+r*r)**3)==0
print('radial L2 primitive:',I2)
print('radial L3 primitive:',I3)
print('PASS (symbolic identities only; no global regularity or blow-up certificate)')
