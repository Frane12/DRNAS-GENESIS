import sympy as s
from fractions import Fraction as F
from random import Random
import json, math
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid, simpson
x,y,z=s.symbols('x y z',real=True); b=s.Matrix([x,y,z]); c=s.Matrix(s.symbols('cx cy cz',real=True)); I=s.eye(3)
Q=b*b.T-b.dot(b)*I/3; Qd=c*b.T+b*c.T-2*b.dot(c)*I/3
frob=lambda A:s.expand(s.trace(A.T*A))
assert s.expand(frob(Q)-s.Rational(2,3)*b.dot(b)**2)==0
assert s.expand(frob(Qd)-2*b.dot(b)*c.dot(c)-s.Rational(2,3)*b.dot(c)**2)==0
assert s.expand(s.Rational(8,3)*b.dot(b)*c.dot(c)-frob(Qd)-s.Rational(2,3)*b.cross(c).dot(b.cross(c)))==0
v=s.symbols('v',real=True); n=s.Matrix([s.sqrt(s.Rational(2,3))*s.cos(v),s.sqrt(s.Rational(2,3))*s.sin(v),1/s.sqrt(3)])
assert s.simplify(n.dot(n)-1)==0
assert s.simplify(n.diff(v).dot(n.diff(v))-s.Rational(2,3))==0
Qv=n*n.T-I/3
assert Qv.applyfunc(lambda x:s.integrate(x,(v,0,2*s.pi)))==s.zeros(3)
w=s.symbols('w',real=True); Qw=Qv.subs(v,w)
assert s.trigsimp(s.trace(Qv*Qw)-s.Rational(4,9)*s.cos(v-w)-s.Rational(2,9)*s.cos(2*(v-w)))==0
rng=Random(707)
for _ in range(1024):
    B=[F(rng.randint(-20,20),rng.randint(1,10)) for i in range(3)]
    C=[F(rng.randint(-20,20),rng.randint(1,10)) for i in range(3)]
    bb=sum(t*t for t in B); cc=sum(t*t for t in C); bc=sum(t*u for t,u in zip(B,C))
    T=[[B[i]*B[j]-(bb/3 if i==j else 0) for j in range(3)] for i in range(3)]
    Td=[[C[i]*B[j]+B[i]*C[j]-(2*bc/3 if i==j else 0) for j in range(3)] for i in range(3)]
    norm=lambda A:sum(t*t for row in A for t in row)
    assert norm(T)==F(2,3)*bb**2
    assert norm(Td)==2*bb*cc+F(2,3)*bc**2
    assert 9*norm(T)+norm(Td)<=3*bb*(2*bb+cc)
# Gaussian log radius b=e^-s^2 n(k s); analytic D,I,V and two numerical A formulas.
rows=[]
for k in (0,1,2,4,8,16,32,64):
    A=2*math.pi**1.5/3*sum(coef*quad(lambda d:math.exp(-3*d-d*d),0,20,weight='cos',wvar=freq,epsabs=1e-12,epsrel=1e-12)[0] for coef,freq in [(4/9,k),(2/9,2*k)])
    t=np.linspace(-8,8,160001); f=np.exp(-t*t); n=np.stack([np.sqrt(2/3)*np.cos(k*t),np.sqrt(2/3)*np.sin(k*t),np.full_like(t,1/np.sqrt(3))],axis=1); q=f[:,None,None]**2*(n[:,:,None]*n[:,None,:]-np.eye(3)[None,:,:]/3)
    K=np.exp(-3*t)[:,None,None]*cumulative_trapezoid(np.exp(3*t)[:,None,None]*q,t,axis=0,initial=0)
    A2=4*math.pi*simpson(np.sum(K*K,axis=(1,2)),x=t)
    D=8*math.pi/3*math.sqrt(math.pi/2)*(3+2*k*k/3); J=math.sqrt(math.pi)/3; lower=32*math.pi**2/9*J**2
    assert A>0 and abs(A2/A-1)<1e-4 and A*D>=lower*(1-1e-10)
    rows.append({'k':k,'A':A,'D':D,'product':A*D,'bound_ratio':A*D/lower,'relative_replay_difference':abs(A2/A-1)})
print(json.dumps({'symbolic_assertions':7,'rational_cases':1024,'numerical_diagnostics':rows,'scope':'initial-state algebra and quadrature, not NS trajectory','universal_regularity':'UNKNOWN'},indent=2))
