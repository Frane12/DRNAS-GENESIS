"""Exact symbolic local 3-D identities in vorticity frame, with all cutoff/viscous terms.
Rotational covariance allows xi=e3 wherever chi(g)>0.
"""
import sympy as sp
a,s1,s2,t1,t2,g,p1,p2,pa,h1,h2,c1,c2,v1,v2,v3,gn,dp,dnorm,pnorm,chi,chip=sp.symbols('a s1 s2 t1 t2 g p1 p2 pa h1 h2 c1 c2 v1 v2 v3 gn dp dnorm pnorm chi chip',real=True)
xi=sp.Matrix([0,0,1]);s=sp.Matrix([s1,s2,0]);C=sp.Matrix([c1,c2,0]);v=sp.Matrix([v1,v2,v3])
S=sp.Matrix([[t1-a/2,t2,s1],[t2,-t1-a/2,s2],[s1,s2,a]])
K0=sp.Matrix([[h1-pa/2,h2,p1],[h2,-h1-pa/2,p2],[p1,p2,pa]])
K=K0+sp.eye(3)*(-sp.trace(S*S)+g/2)/3
px=sp.Matrix([p1,p2,0])
dx=s+C;DSxi=-S*S*xi-K*xi+v
ad=xi.dot(DSxi)+2*dx.dot(S*xi)
sd=DSxi+S*dx-ad*xi-a*dx
gd=2*a*g+gn
rA=a*a/2;rU=sp.Rational(5,12)*s.dot(s);rV=g/12;rW=sp.Rational(5,12)*(pa+pnorm)
direct=[chi*a*ad+chip*gd*rA,chi*sp.Rational(5,6)*s.dot(sd)+chip*gd*rU,chi*gd/12+chip*gd*rV,chi*sp.Rational(5,12)*(dp+2*dx.dot(px)+dnorm)+chip*gd*rW]
X=chi*sp.Rational(5,3)*a*s.dot(s);Y=chi*a*g/6;Q=chi*sp.Rational(5,6)*s.dot(px)
F_A=chi*(-a**3/2+a*2*(t1*t1+t2*t2)/3-a*pa)
F_W=chi*sp.Rational(5,12)*(dp+dnorm)
eA=chi*a*(xi.dot(v)+2*s.dot(C))+chip*gd*rA
eU=chi*sp.Rational(5,6)*s.dot(v+(S-a*sp.eye(3))*C)+chip*gd*rU
eV=chi*gn/12+chip*gd*rV
eW=chi*sp.Rational(5,6)*C.dot(px)+chip*gd*rW
reduced=[F_A+X-Y+eA,-X-Q+eU,Y+eV,F_W+Q+eW]
for name,x,y in zip(('A','U','V','W'),direct,reduced):
 assert sp.expand(x-y)==0
 print(name,'exact residual',sp.expand(x-y))
for name,x,y in [('W+U',direct[3]+direct[1],F_W-X+eW+eU),('W+U+A',direct[3]+direct[1]+direct[0],F_W+F_A-Y+eW+eU+eA),('total',sum(direct),F_W+F_A+eW+eU+eA+eV)]:
 assert sp.expand(x-y)==0
 print(name,'exact residual',sp.expand(x-y))
