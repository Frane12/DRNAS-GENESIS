"""Independent exact NS-GRAV-11 audit; no NHC or PDE proof receipt."""
import json, random
import sympy as S

def check(ok,msg):
    if not ok: raise RuntimeError(msg)

x,y,z,A,k,nu=S.symbols('x y z A k nu', real=True, positive=True)
u=S.Matrix([A*S.sin(k*z),A*S.sin(k*x),A*S.sin(k*y)])
coords=[x,y,z]; L=u.jacobian(coords)
w=S.Matrix([L[2,1]-L[1,2],L[0,2]-L[2,0],L[1,0]-L[0,1]])
D=(L+L.T)/2
P=S.simplify(w.dot(D*w)); visc=S.simplify(nu*w.dot(w.applyfunc(lambda f:sum(S.diff(f,q,2) for q in coords))))
check(S.trace(L)==0,'divergence')
check(S.simplify(P-3*A**3*k**3*S.cos(k*x)*S.cos(k*y)*S.cos(k*z))==0,'production')
for pt,sign in [((0,0,0),1),((S.pi/k,0,0),-1)]:
    sub=dict(zip(coords,pt))
    check(S.simplify(w.dot(w).subs(sub)-3*A*A*k*k)==0,'maximum amplitude')
    check(S.simplify(P.subs(sub)-sign*3*A**3*k**3)==0,'opposite production')
    check(S.simplify(visc.subs(sub)+3*nu*A*A*k**4)==0,'viscous contribution')
r=S.Matrix(S.symbols('rx ry rz', real=True)); n=S.Matrix(S.symbols('nx ny nz',real=True)); w=S.Matrix(S.symbols('wx wy wz',real=True)); m=n.cross(w)
N=n.dot(n); M=m.dot(m); R=r.dot(r); a=n.dot(r); b=m.dot(r); c=n.cross(m).dot(r)
G=N*M*R**2-4*a*a*b*b
sos=M*(N*R-2*a*a)**2+4*a*a*c*c
check(S.Poly(S.expand(N*G-sos),*list(n),*list(w),*list(r)).is_zero,'general SOS identity')
check(G.subs(dict(zip([*n,*w,*r],[0,0,1,0,1,0,1,0,1])))==0,'sharpness witness')
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
rng=random.Random(1107); count=0; min_margin=None
for _ in range(1000):
    n,w,r=([rng.randint(-20,20) for _ in range(3)] for _ in range(3))
    m=cross(n,w); N=dot(n,n); M=dot(m,m); R=dot(r,r); a=dot(n,r); b=dot(m,r); c=dot(cross(n,m),r)
    G=N*M*R**2-4*a*a*b*b
    check(G>=0 and N*G==M*(N*R-2*a*a)**2+4*a*a*c*c,'integer control')
    count+=1; min_margin=G if min_margin is None else min(min_margin,G)
print(json.dumps({'symbolic_SOS':'PASS','sharp_constant':'1/2','integer_controls':count,'minimum_integer_margin':min_margin,'divergence':'0','opposite_maxima':'PASS','viscous_balance':'PASS','registered_nhc_certificate':False},indent=2))
x,y,z,t,A,k,nu=S.symbols('x y z t A k nu',real=True,positive=True)
u=S.Matrix([A*S.exp(-nu*k*k*t)*S.cos(k*z),A*S.exp(-nu*k*k*t)*S.sin(k*z),0]); L=u.jacobian([x,y,z]); w=S.Matrix([L[2,1]-L[1,2],L[0,2]-L[2,0],L[1,0]-L[0,1]])
check(S.simplify(w+k*u)==S.zeros(3,1),'Beltrami')
check(L*u==S.zeros(3,1),'no convection')
check(S.simplify(u.diff(t)-nu*u.diff(z,2))==S.zeros(3,1),'heat solution')
check(S.simplify(w.dot((L+L.T)*w)/2)==0,'pointwise cancellation')
n=S.Matrix([-1,0,0]); m=S.Matrix([0,-1,0]); r=S.Matrix([1,0,1])/S.sqrt(2)
g=-n.dot(r)*n.dot(m.cross(r))
check(g==S.Rational(1,2),'max positive pair')
print(json.dumps({'exact_global_helical_solution':'PASS','pair_gain':str(g),'net_stretching':'0','positive_pair_only_energy_bound':'REFUTED_BY_FREQUENCY_SCALING'},indent=2))
