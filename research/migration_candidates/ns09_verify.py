import sympy as s
import numpy as np
from fractions import Fraction
x,y,z,t=s.symbols('x y z t', real=True)
A,nu=s.symbols('A nu',positive=True)
coords=(x,y,z)
B=s.Matrix([s.sin(z)+s.cos(y),s.sin(x)+s.cos(z),s.sin(y)+s.cos(x)])
a=A*s.exp(-nu*t); u=a*B
e=s.expand(u.dot(u)/2); p=-e
simp=lambda f:s.trigsimp(s.expand(f))
grad=lambda f:s.Matrix([s.diff(f,c) for c in coords])
lap=lambda f:sum(s.diff(f,c,2) for c in coords)
J=u.jacobian(coords); adv=J*u; curl=s.Matrix([s.diff(u[2],y)-s.diff(u[1],z),s.diff(u[0],z)-s.diff(u[2],x),s.diff(u[1],x)-s.diff(u[0],y)])
res=u.diff(t)+adv+grad(p)-nu*u.applyfunc(lap)
diss=nu*sum(v*v for v in J); power=-u.dot(grad(p)); convection=-u.dot(grad(e))
assert simp(s.trace(J))==0
assert all(simp(v)==0 for v in curl-u)
assert all(simp(v)==0 for v in res)
assert simp(lap(p)+s.trace(J*J))==0
assert simp(power+convection)==0
assert simp(e.diff(t)+u.dot(grad(e))+u.dot(grad(p))-nu*lap(e)+diss)==0
for point in [(0,0,0),(s.pi,s.pi,s.pi)]:
 sub=dict(zip(coords,point)); sub[t]=0
 vals=[s.simplify(q.subs(sub)) for q in (power,diss,convection)]
 print('point',point,'pressure, dissipation, convection',vals)
assert s.simplify(power.subs({x:0,y:0,z:0,t:0})-3*A**3)==0
assert s.simplify(diss.subs({x:0,y:0,z:0,t:0})-3*nu*A**2)==0
# Exact algebraic bound for the gradient of the pressure kernel contracted with a tensor vv^T.
w=s.symbols('w', real=True)
poly=s.expand((3-9*w)**2+36*w*(1-w))
assert s.expand(36-poly-9*(1-w)*(5*w+3))==0
print('kernel polynomial:',poly,'gap factor:',s.factor(36-poly))
# Direct differentiation of the pressure kernel, independent algebra check.
X=s.Matrix(s.symbols('X Y Z',real=True)); V=s.Matrix(s.symbols('v1 v2 v3',real=True)); R=s.sqrt(X.dot(X)); q=V.dot(X); vv=V.dot(V)
K=(3*q*q/R**5-vv/R**3)/(4*s.pi)
actual=s.Matrix([s.diff(K,c) for c in X]); pred=(6*q*V/R**5+3*vv*X/R**5-15*q*q*X/R**7)/(4*s.pi)
assert all(s.simplify(v)==0 for v in actual-pred)
# Independent finite grid samples of actual pressure work (not a time simulation).
n=64; grid=2*np.pi*np.arange(n)/n; xx,yy,zz=np.meshgrid(grid,grid,grid,indexing='ij',sparse=True)
b1=np.sin(zz)+np.cos(yy); b2=np.sin(xx)+np.cos(zz); b3=np.sin(yy)+np.cos(xx)
g1=b2*np.cos(xx)-b3*np.sin(xx);g2=-b1*np.sin(yy)+b3*np.cos(yy);g3=b1*np.cos(zz)-b2*np.sin(zz)
f=b1*g1+b2*g2+b3*g3
print('grid',n**3,'min max mean',f.min(),f.max(),f.mean())
print('fraction positive negative near zero',np.mean(f>1e-12),np.mean(f< -1e-12),np.mean(abs(f)<=1e-12))
print('A/nu | pressure/diss at origin')
for ratio in (1,2,4,8,16,32):print(ratio,ratio)
print('PASS: exact identities and kernel bound; no universal regularity result.')
