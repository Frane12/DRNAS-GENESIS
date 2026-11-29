"""Standalone exact LYAP03 experiment; not integrated DRNAS or global regularity proof."""
import sympy as s
from itertools import product
from time import perf_counter
start=perf_counter()
x,y,z=s.symbols('x y z', real=True)
a,b,c,d,k,nu=s.symbols('a b c d k nu', real=True)
X,Y,W=s.symbols('X Y W',nonzero=True)
coords=(x,y,z)
def avg(f):
    def repl(t):
        p=s.expand(t.args[0]/k)
        m,n,l=(p.coeff(q) for q in coords)
        assert all(i.is_Integer for i in (m,n,l))
        e=X**m*Y**n*W**l
        return (e-1/e)/(2*s.I) if t.func==s.sin else (e+1/e)/2
    g=s.expand(s.expand(f).replace(lambda t:t.func in (s.sin,s.cos),repl))
    return s.factor(g.coeff(X,0).coeff(Y,0).coeff(W,0))
def curl(u):return s.Matrix([s.diff(u[2],y)-s.diff(u[1],z),s.diff(u[0],z)-s.diff(u[2],x),s.diff(u[1],x)-s.diff(u[0],y)])
u=s.Matrix([a*s.sin(k*y),b*s.sin(k*z),c*s.sin(k*x)+d*s.sin(k*(x+y))])
J=u.jacobian(coords); D=(J+J.T)/2; w=curl(u)
assert s.simplify(s.trace(J))==0
E=avg(u.dot(u))/2; Z=avg(w.dot(w))/2
P=avg(sum(s.diff(v,q)**2 for v in w for q in coords))/2
T=avg(w.dot(D*w)); H=avg(u.dot(w)); strain2=avg(s.trace(D*D)); strain3=avg(s.trace(D**3))
vals={'E':E,'Z':Z,'P':P,'stretching':T,'helicity':H,'strain2':strain2,'strain3':strain3,'Zdot':s.factor(T-2*nu*P)}
for name,val in vals.items(): print(name, s.factor(val))
assert s.simplify(T+s.Rational(4,3)*strain3)==0
assert s.simplify(strain2-Z)==0
assert s.simplify(T+a*c*d*k**3/4)==0
# Even observables and signed stretching in exact paired integer examples.
for v in [(16,16,16,-16),(16,16,16,16),(20,1,20,-20),(20,1,20,20)]:
    sub=dict(zip((a,b,c,d,k,nu),(*v,1,1)))
    print('case',v,{n:str(s.factor(f.subs(sub))) for n,f in vals.items()})
# Optimal stretching under fixed mean kinetic energy: |acd| <= ((a²+c²+d²)/3)^(3/2).
# AM-GM, with b=0 for equality; uniform bound in this family, not all NS.
A=s.symbols('A',positive=True)
sub={a:A,b:0,c:A,d:-A}
print('AMGM equality',E.subs(sub),T.subs(sub))
# Optimize initial enstrophy production ratio for a,c,d with given E via exact weighted AM-GM.
# T/P = |acd|/(a²+b²+c²+4d²) * k^-1. For b=0,a=c by AM-GM.
# Fix R²=a²+c²+d², r=|d|/R. Ratio normalized = r(1-r²)/(2(1+3r²)).
r=s.symbols('r',real=True); f=r*(1-r*r)/(2*(1+3*r*r)); df=s.factor(s.diff(f,r))
print('ratio shape',f,'derivative',df,'stationary',s.solve(s.together(df).as_numer_denom()[0],r))
rstar=s.sqrt((2*s.sqrt(3)-3)/3) # check stationary
assert s.simplify(df.subs(r,rstar))==0
fstar=s.simplify(f.subs(r,rstar))
print('rstar',rstar,'fstar',fstar,'numeric',fstar.evalf(12),'critical R/(nu*k)',s.N(2/fstar,12))
print('elapsed',perf_counter()-start)
# Independent integer quadrature on a 4^3 grid, exact for the frequencies of these integrands.
from fractions import Fraction as Q
from itertools import product
C=(1,0,-1,0); S=(0,1,0,-1)
for aa,bb,cc,dd in [(16,16,16,-16),(16,16,16,16),(12,1,12,-7)]:
    accum=[0]*5
    for i,j,l in product(range(4),repeat=3):
        U=(aa*S[j],bb*S[l],cc*S[i]+dd*S[(i+j)%4])
        # k=1
        J=((0,aa*C[j],0),(0,0,bb*C[l]),(cc*C[i]+dd*C[(i+j)%4],dd*C[(i+j)%4],0))
        w=(J[2][1]-J[1][2],J[0][2]-J[2][0],J[1][0]-J[0][1])
        Dw=((0,-dd*S[(i+j)%4],-0),) # not used; direct gradients below
        gradw=((-dd*S[(i+j)%4],-dd*S[(i+j)%4],bb*S[l]),(cc*S[i]+dd*S[(i+j)%4],dd*S[(i+j)%4],0),(0,aa*S[j],0))
        terms=(sum(v*v for v in U),sum(v*v for v in w),sum(v*v for row in gradw for v in row),sum(w[m]*J[m][n]*w[n] for m,n in product(range(3),repeat=2)),sum(v*q for v,q in zip(U,w)))
        accum=[a0+v for a0,v in zip(accum,terms)]
    independent=[Q(v,128 if i<3 else 64) for i,v in enumerate(accum)]
    sub=dict(zip((a,b,c,d,k,nu),(aa,bb,cc,dd,1,1)))
    expected=[Q(str(v.subs(sub))) for v in (E,Z,P,T,H)]
    assert independent==expected,(independent,expected)
    print('INDEPENDENT PASS', (aa,bb,cc,dd), 'E,Z,P,T,H:',independent, 'Zdot',independent[3]-2*independent[2])
