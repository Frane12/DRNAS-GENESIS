import sympy as s
x,y,z=s.symbols('x y z',real=True)
r2=x*x+y*y+z*z
w=s.Matrix([-y,x,0])*s.exp(-r2)
J=w.jacobian([x,y,z]); div=s.simplify(s.trace(J))
lap=w.applyfunc(lambda f:sum(s.diff(f,q,2) for q in (x,y,z)))
assert div==0
assert s.simplify(lap-(4*r2-10)*w)==s.zeros(3,1)
assert s.simplify(s.trace(J*J).subs({x:0,y:0,z:0}))==-2
assert s.simplify(w.dot(s.Matrix([s.diff(w.dot(w),q) for q in (x,y,z)])))==0
norm2=s.simplify(s.integrate((x*x+y*y)*s.exp(-2*r2),(x,-s.oo,s.oo),(y,-s.oo,s.oo),(z,-s.oo,s.oo)))
D=s.simplify(s.integrate((10-4*r2)*(x*x+y*y)*s.exp(-2*r2),(x,-s.oo,s.oo),(y,-s.oo,s.oo),(z,-s.oo,s.oo)))
E=norm2/2
assert s.simplify(D/E)==10
a=s.symbols('a',real=True); m=-a; volume=3; p=-2*a
G=3-2*(a+1); W=3-3*a; V=3+m+2*p
assert G.subs(a,1)==-1 and V.subs(a,1)==-2 and W.subs(a,1)==0
assert G.subs(a,s.Rational(3,2))==-2 and V.subs(a,s.Rational(3,2))-W.subs(a,s.Rational(3,2))==-3
T,t,nu=s.symbols('T t nu',positive=True)
ell=s.sqrt(20*nu*(T-t))
assert s.simplify(s.diff(E*ell,t)+nu*D/ell)==0
print('divergence:',div,'; tr((grad w)^2) at origin:',-2)
print('E_w =',E,'; G_w =',D,'; G_w/E_w =',s.simplify(D/E))
print('exact scaling and energy identity: PASS; native_CORE=NOT_RUN; universal_regularity=UNKNOWN')
