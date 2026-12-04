"""Exact local reference for NS-GRAV-13, not an NHC receipt."""
import sympy as s
import json
def check(ok,msg):
    if not ok: raise RuntimeError(msg)
x,y,z,e,nu=s.symbols('x y z e nu', real=True)
X=[x,y,z]
h=5*s.sin(y)-4*s.sin(2*y)+s.sin(3*y)
u=s.Matrix([s.sin(z)+e*h,s.sin(x),2*s.sin(y)])
A=u.jacobian(X); S=(A+A.T)/2
w=s.Matrix([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
p=e*s.cos(x)*(5*s.cos(y)-s.Rational(16,5)*s.cos(2*y)+s.Rational(3,5)*s.cos(3*y))
H=s.hessian(p,X)
check(s.trigsimp(s.trace(H)+s.trace(A*A))==0,'pressure Poisson')
check(s.trace(A)==0,'divergence')
check(all(s.diff(h,y,i).subs(y,0)==0 for i in range(5)),'local jets')
pt={x:0,y:0,z:0}; a=A.subs(pt); ss=S.subs(pt); ww=w.subs(pt); hh=H.subs(pt)
W2=ww.dot(ww); alpha=ww.dot(ss*ww)/W2
lap=lambda M:M.applyfunc(lambda f:sum(s.diff(f,q,2) for q in X)).subs(pt)
dw=ss*ww+nu*lap(w); ds=-(a*a+(a*a).T)/2-hh+nu*lap(S)
dalpha=s.simplify((2*dw.dot(ss*ww)+ww.dot(ds*ww)-2*alpha*ww.dot(dw))/W2)
press=s.simplify(-ww.dot(hh*ww)/W2)
turn=s.simplify((ss*ww).dot(ss*ww)/W2-alpha**2)
visc=s.simplify(nu*(ww.dot(lap(S)*ww)/W2+2*(ss*ww-alpha*ww).dot(lap(w))/W2))
check(s.simplify(dalpha-(-alpha**2+turn+press+visc))==0,'stretching identity')
check(s.simplify(press-s.Rational(6,5)*e)==0,'pressure sign')
check(s.simplify(dalpha-(s.Rational(6,5)*e-nu-s.Rational(1,2)))==0,'exact rate')
E=s.simplify(sum(s.integrate(s.integrate(s.integrate(ui**2,(x,0,2*s.pi)),(y,0,2*s.pi)),(z,0,2*s.pi)) for ui in u)/(2*(2*s.pi)**3))
check(E==21*e**2/2+s.Rational(3,2),'energy')
pt2={x:0,y:0,z:s.pi/2}
n=ww/s.sqrt(W2); w2=w.subs(pt2); m=w2/s.sqrt(w2.dot(w2)); q=s.simplify(n.dot(m)); H2=H.subs(pt2)
J=s.simplify(-m.dot((s.eye(3)-n*n.T)*hh*n)-n.dot((s.eye(3)-m*m.T)*H2*m))
ep=(n+m)/s.sqrt(2*(1+q)); em=(n-m)/s.sqrt(2*(1-q)); Hb=(hh+H2)/2
G=s.simplify(em.dot(Hb*em)-ep.dot(Hb*ep)); recon=s.simplify((1-q*q)*G+q*s.sqrt(1-q*q)*ep.dot((hh-H2)*em))
check(s.simplify(J-recon)==0 and J==3*s.sqrt(30)*e/25,'pair pressure identity')
check(G==18*s.sqrt(30)*e/25,'bisector pressure identity')
print(json.dumps({'local_exact_audit':'PASS','energy':str(E),'alpha':str(alpha),'alpha_rate':str(dalpha),'plus_rate':str(dalpha.subs({e:1,nu:s.Rational(1,100)})),'minus_rate':str(dalpha.subs({e:-1,nu:s.Rational(1,100)})),'q':str(q),'J_p':str(J),'G_p':str(G),'registered_nhc_certificate':False,'physical_validation':False},indent=2))
